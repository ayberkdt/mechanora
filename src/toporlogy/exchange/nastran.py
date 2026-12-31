"""Bulk data of Nastran (``docs/foundations/prereg/GP_G9c_nastran.md``).

    m, said = read_bdf("wing.bdf")             # the model, and what of the file was understood
    write_bdf("again.bdf", m)                  # in toporlogy.exchange.nastran_write

Read are the three ways to write a card (fields of 8, of 16, between commas), executive and case control as far as they
say which loads and conditions belong together, and the cards of :data:`CARDS`: nodes in any coordinate system, solids,
shells, laminates, bars, beams, springs, masses, rigid elements, elastic materials, forces, pressures, weight, rotation,
temperatures, statics (SOL 101), modes (103) and buckling (105). **This is a small part of the language.** Every card
of the file has a line in the report, those that are not taken in as well.

What Nastran says in another way than the model:

* A subcase stands for itself: it is a step with all its loads and conditions.
* Offsets of bars, masses and bushes, and bushes with a length, get nodes of their own that follow rigidly; that is how
  they are meant. A pressure that varies over a side, and loads on a part of a bar, become the forces at the nodes that
  do the same work.
* ``PARAM, WTMASS`` multiplies densities and masses.
* A direction of fibres that is given by an angle from the first side of an element becomes a coordinate system for all
  elements that share it.
* Nastran lumps its masses if it is not told otherwise, and its shells and bricks are of a kind of their own. The report
  calls that "approximate".
"""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from functools import partial
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.core.digest import file_digest
from toporlogy.exchange.bulk_data import (ELASTIC_CARDS, KNOWN_ONLY, NASTRAN_CELLS, OUTPUT_REQUESTS, PARAMETERS,
                                          RIGID_IN_SHEAR, SHELL_CARDS, SILENT_CARDS, SOLUTIONS, BulkDataError, Card,
                                          bulk_cards, component_digits, nastran_order, numbers_of_rectangles,
                                          real_number,
                                          section_rectangles)
from toporlogy.exchange.compatibility import Compatibility
from toporlogy.exchange.model import (Axes, CellBlock, EngineeringModel, Equation, Held, PlyData, LoadData, Material,
                                      Nodes,
                                      Rigid, SectionData, Step, Units)
from toporlogy.fem.frame import Section
from toporlogy.fem.mesh.cells import cell_kind, faces
from toporlogy.fem.mesh.quadrature import rule

__all__ = ["CARDS", "read_bdf"]


class _Reader:
    """Collects the cards of a file and puts the model together at the end; the order of cards does not matter."""

    def __init__(self, path: Path, units: Units | None) -> None:
        self.path, self.units = path, units or Units()
        self.said = Compatibility(path.name, "Nastran bulk data")
        self.cards: dict[str, list[Card]] = {}
        self.sol, self.title = 0, ""
        self.case: list[tuple[int, dict[str, str]]] = []
        self.lines: list[str] = []
        self.next_node = self.next_element = 0
        self.param: dict[str, str] = {}

    def say(self, word: str, level: str, why: str = "", line: int | None = None, times: int = 1) -> None:
        self.said.add(word, level, why, line, times)

    # ---------------------------------------------------------------------------------------- the three parts of a file
    def _included(self, path: Path, depth: int = 0) -> list[str]:
        """The lines of a file with those that it includes. Only files beside the first one are opened."""
        text = path.read_text(encoding="utf-8", errors="replace")
        if "\0" in text:
            raise BulkDataError(f"{path.name}: not a text file")
        out: list[str] = []
        rows = text.splitlines()
        i = 0
        while i < len(rows):
            row = rows[i]
            i += 1
            if not re.match(r"\s*INCLUDE\s*['\"]?", row, re.I) or "=" in row.split("$")[0]:
                out.append(row)
                continue
            name = row.split("$")[0].strip()[7:].strip()
            while name[:1] in "'\"" and name.count(name[:1]) < 2 and name and i < len(rows):
                name += rows[i].split("$")[0].strip()
                i += 1
            name = name.strip("'\" ")
            other = (path.parent / name).resolve()
            if other.parent != self.path.resolve().parent or not other.is_file():
                raise BulkDataError(f"{path.name}: INCLUDE {name!r} is not a file beside {self.path.name}; "
                                    "others are not opened")
            if depth > 8:
                raise BulkDataError(f"{path.name}: files that include each other")
            self.say("INCLUDE", "supported")
            out += self._included(other, depth + 1)
        return out

    def run(self) -> EngineeringModel:
        rows = self._included(self.path)
        begin = next((i for i, r in enumerate(rows) if re.match(r"\s*BEGIN(\s+BULK)?\s*(\$.*)?$", r, re.I)), None)
        end = next((i for i, r in enumerate(rows) if re.match(r"\s*CEND\b", r, re.I)), None)
        if begin is not None:
            self._control(rows[:begin], -1 if end is None else end)
        elif end is not None:
            raise BulkDataError(f"{self.path.name}: CEND without BEGIN BULK")
        bulk = [(i + 1, r) for i, r in enumerate(rows) if begin is None or i > begin]
        stop = next((k for k, (_, r) in enumerate(bulk) if re.match(r"\s*ENDDATA\b", r, re.I)), len(bulk))
        for c in bulk_cards(bulk[:stop]):
            self.cards.setdefault(c.name, []).append(c)
        if not self.cards:
            raise BulkDataError(f"{self.path.name}: no bulk data")
        return self._model()

    def _control(self, rows: list[str], end: int) -> None:
        for i, r in enumerate(rows[:max(end, 0)]):
            t = r.split("$")[0].strip().upper()
            w = re.split(r"[\s,=]+", t)
            if w[0] == "SOL" and len(w) > 1:
                self.sol = int(w[1]) if w[1].isdigit() else SOLUTIONS.get(w[1], 0)
                kind = {101: "statics", 103: "modes", 105: "buckling"}.get(self.sol)
                self.say(f"SOL {w[1]}", "supported" if kind else "unsupported",
                         kind or "a solution that is not calculated here", i + 1)
            elif w[0] and w[0] not in ("CEND", "ID", "APP", "TIME", "DIAG", "NASTRAN", "ECHO", "ASSIGN", "INIT"):
                self.say(f"executive {w[0]}", "unknown", "a statement that this reader does not know", i + 1)
            elif w[0] and w[0] != "CEND":
                self.say(f"executive {w[0]}", "supported", "no part of the model", i + 1)
        base: dict[str, str] = {}
        own, more = base, False
        for i, r in enumerate(rows[end + 1:], end + 2):
            t = r.split("$")[0].strip()
            if more or not t:
                more = more and t.endswith(",")
                continue
            head = re.match(r"([A-Za-z][A-Za-z0-9]*)\s*(\([^)]*\))?\s*=?\s*(.*)$", t)
            if not head:
                self.say("case control", "unknown", "a line that is no statement", i)
                continue
            word, option, value = head[1].upper(), (head[2] or "").upper(), head[3].strip()
            more = t.endswith(",")
            if word == "SUBCASE":
                own = dict(base)
                self.case.append((int(re.split(r"\D", value)[0] or 0), own))
                self.say("SUBCASE", "supported", "", i)
            elif word in ("SUBCOM", "SYM", "SYMCOM", "SUBSEQ", "REPCASE"):
                self.say(word, "unsupported", "sums of subcases", i)
                own = {}
            elif word in ("SPC", "MPC", "LOAD", "METHOD", "STATSUB"):
                own[word] = value
                self.say(f"{word} =", "supported", "", i)
            elif word in ("TEMPERATURE", "TEMP"):
                own["TEMPERATURE" + (option or "(BOTH)")] = value
                self.say("TEMPERATURE =", "supported", "", i)
            elif word in ("TITLE", "SUBTITLE", "LABEL"):
                own[word] = value
                self.title = self.title or (value if word == "TITLE" else "")
                self.say(word, "supported", "", i)
            elif word == "PARAM":
                key, _, v = value.strip(", ").partition(",")
                self._parameter(key.strip().upper(), v.strip(), i)
            elif word in OUTPUT_REQUESTS:
                self.say(word, "supported", "asks for results; no part of the model", i)
            elif word in ("ANALYSIS",) and value.upper() in ("STATICS", "STATIC", "MODES", "BUCK", "BUCKLING"):
                self.say(word, "supported", "", i)
            else:
                self.say(f"{word} =", "unsupported", "not read", i)
        if not self.case and base and self.sol:
            self.case = [(1, base)]

    def _parameter(self, name: str, value: str, line: int) -> None:
        self.param[name] = value
        if name in ("WTMASS",):
            self.say(f"PARAM {name}", "supported", "", line)
        elif name in ("LGDISP", "LARGEDEF") and value.strip() not in ("-1", "", "0"):
            self.say(f"PARAM {name}", "decision", "large displacements were asked for; this package solves the linear "
                     "problem", line)
        elif name == "INREL" and value.strip() != "0":
            self.say(f"PARAM {name}", "unsupported", "a structure without supports", line)
        elif name in PARAMETERS or name in ("LGDISP", "INREL"):
            self.say(f"PARAM {name}", "supported", "no part of the model", line)
        else:
            self.say(f"PARAM {name}", "unknown", "a parameter that this reader does not know", line)

    # ---------------------------------------------------------------------------------------- places
    def of(self, *names: str) -> list[Card]:
        out = []
        for n in names:
            for c in self.cards.get(n, []):
                self.say(n, "supported", "", c.line)
                out.append(c)
        return out

    def _systems(self) -> None:
        """Coordinate systems as (kind, origin, axes as rows) in global axes; each may be given in another one."""
        self.system: dict[int, tuple[str, np.ndarray, np.ndarray]] = {0: ("rectangular", np.zeros(3), np.eye(3))}
        names = {"R": "rectangular", "C": "cylindrical", "S": "spherical"}
        left = [(c, names[c.name[-1]]) for c in self.of("CORD2R", "CORD2C", "CORD2S")]
        ones = [(c, k, names[c.name[-1]]) for c in self.of("CORD1R", "CORD1C", "CORD1S")
                for k in range(0, len(c.fields), 4)]
        self.by_nodes = {c.whole(k): (c, k, kind) for c, k, kind in ones}
        while left:
            rest = []
            for c, kind in left:
                r = c.whole(1, 0)
                if r not in self.system:
                    rest.append((c, kind))
                    continue
                P = self.place(r, c.reals(2, 9).reshape(3, 3))
                self._system(c, c.whole(0), kind, P)
            if len(rest) == len(left):
                c = rest[0][0]
                if c.whole(1, 0) in self.by_nodes:
                    raise BulkDataError(f"line {c.line}: {c.name} given in a system by nodes is not read")
                raise BulkDataError(f"line {c.line}: {c.name} {c.whole(0)}: there is no coordinate system "
                                    f"{c.whole(1, 0)}")
            left = rest

    def _system(self, c: Card, number: int, kind: str, P: np.ndarray) -> None:
        z = P[1] - P[0]
        x = P[2] - P[0]
        size = float(np.linalg.norm(z))
        z = z / size if size > 0 else z
        x = x - (x @ z) * z
        if not (size > 0.0 and np.linalg.norm(x) > 1e-12 * size):
            raise BulkDataError(f"line {c.line}: {c.name} {number}: its three points lie on a line")
        x = x / np.linalg.norm(x)
        self.system[number] = (kind, P[0], np.stack([x, np.cross(z, x), z]))

    def _find(self, number: int, c: Card) -> tuple[str, np.ndarray, np.ndarray]:
        if number not in self.system:
            raise BulkDataError(f"line {c.line}: {c.name}: there is no coordinate system {number}")
        return self.system[number]

    def place(self, system: int, X: np.ndarray) -> np.ndarray:
        """Places (n, 3) given in a system, in global axes."""
        kind, o, R = self.system[system]
        q = np.atleast_2d(X)
        if kind == "cylindrical":
            a = np.radians(q[:, 1])
            q = np.stack([q[:, 0] * np.cos(a), q[:, 0] * np.sin(a), q[:, 2]], axis=1)
        elif kind == "spherical":
            a, b = np.radians(q[:, 1]), np.radians(q[:, 2])
            q = np.stack([q[:, 0] * np.sin(a) * np.cos(b), q[:, 0] * np.sin(a) * np.sin(b), q[:, 0] * np.cos(a)],
                         axis=1)
        return np.asarray(o + q @ R)

    def directions(self, system: int, x: np.ndarray) -> np.ndarray:
        """(3, 3): the directions 1, 2, 3 of a system at a place, as rows."""
        kind, o, R = self.system[system]
        if kind == "rectangular":
            return R
        d = R @ (x - o)
        a = math.atan2(d[1], d[0]) if math.hypot(d[0], d[1]) > 1e-9 * max(float(np.abs(d).max()), 1e-300) else 0.0
        c, s = math.cos(a), math.sin(a)
        if kind == "cylindrical":
            return np.asarray(np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]) @ R)
        t = math.atan2(math.hypot(d[0], d[1]), d[2])
        u, v = math.sin(t), math.cos(t)
        return np.asarray(np.array([[u * c, u * s, v], [v * c, v * s, -u], [-s, c, 0.0]]) @ R)

    def _nodes(self) -> None:
        preset = {k: c.fields[k] for c in self.of("GRDSET") for k in (1, 5, 6) if len(c.fields) > k and c.fields[k]}
        cards = self.of("GRID")
        if not cards:
            raise BulkDataError(f"{self.path.name}: no GRID")
        self._systems()
        ids, where, move, self.locked = [], [], [], []
        X = np.zeros((len(cards), 3))
        for i, c in enumerate(cards):
            g = replace(c, fields=tuple((*c.fields, *[""] * 8)[:8])) if len(c.fields) < 8 else c
            f = list(g.fields)
            for k, v in preset.items():
                f[k] = f[k] or v
            g = replace(g, fields=tuple(f))
            ids.append(g.whole(0))
            where.append(g.whole(1, 0))
            X[i] = g.reals(2, 3)
            move.append(g.whole(5, 0))
            if g.fields[6]:
                self.locked.append((ids[-1], component_digits(g.fields[6], c)))
        self.ids = np.array(ids, np.int64)
        if len(np.unique(self.ids)) < len(ids):
            u, n = np.unique(self.ids, return_counts=True)
            raise BulkDataError(f"{self.path.name}: GRID {int(u[n > 1][0])} is given {int(n.max())} times")
        self.X = np.full((len(ids), 3), np.nan)
        place = np.array(where)
        self.row = {k: i for i, k in enumerate(ids)}
        todo = set(np.unique(place).tolist())
        while todo:
            ready = [s for s in todo if s in self.system]
            for s in ready:
                on = place == s
                self.X[on] = self.place(s, X[on])
            for number, (c, k, kind) in list(self.by_nodes.items()):
                g3 = [c.whole(k + 1 + j) for j in range(3)]
                if number not in self.system and all(np.isfinite(self.X[self.row[v]]).all() for v in g3
                                                     if v in self.row):
                    if any(v not in self.row for v in g3):
                        raise BulkDataError(f"line {c.line}: {c.name}: a node that is not there")
                    self._system(c, number, kind, self.X[[self.row[v] for v in g3]])
            if not ready:
                gone = sorted(todo - set(self.system))
                if gone and not any(n in self.system for n in todo):
                    raise BulkDataError(f"{self.path.name}: GRID in coordinate system {gone[0]}, which is not there")
            todo -= set(ready)
        self.move = np.array(move)
        for s in np.unique(self.move).tolist():
            if s > 0 and s not in self.system:
                raise BulkDataError(f"{self.path.name}: GRID that moves in coordinate system {s}, which is not there")
            if s < 0:
                self.say("GRID", "unsupported", "a point of a fluid (displacement system -1)")
            if s > 0 and self.system[s][0] != "rectangular":
                _, o, R = self.system[s]
                d = (self.X[self.move == s] - o) @ R.T
                r = np.hypot(d[:, 0], d[:, 1])
                on = int((r <= 1e-6 * np.abs(d).max(initial=0.0)).sum())
                if on:
                    self.say("GRID", "approximate", "on the axis of the system that it moves in: its directions are "
                             "not defined there", None, on)
        self.next_node = int(self.ids.max()) + 1
        self.new_nodes: list[tuple[int, np.ndarray]] = []

    def node(self, number: int, c: Card) -> int:
        if number not in self.row:
            raise BulkDataError(f"line {c.line}: {c.name}: there is no GRID {number}")
        return self.row[number]

    def at(self, number: int, c: Card) -> np.ndarray:
        return np.asarray(self.X[self.node(number, c)])

    def _another_node(self, x: np.ndarray) -> int:
        k = self.next_node
        self.next_node += 1
        self.new_nodes.append((k, np.asarray(x, float)))
        return k

    def _own_axes(self, number: int) -> np.ndarray | None:
        """The directions in which conditions and forces of a node are given, or None: the global ones."""
        s = int(self.move[self.row[number]]) if number in self.row else 0
        return None if s <= 0 else self.directions(s, self.X[self.row[number]])

    # ---------------------------------------------------------------------------------------- materials
    def _materials(self) -> None:
        self.material: dict[str, Material] = {}
        self.law: dict[int, str] = {}
        for c in self.of("MAT1"):
            E, G, nu = c.get(1, 0.0), c.get(2, 0.0), c.get(3, "", str)
            v = real_number(nu) if nu else None
            if not E > 0.0 and G > 0.0 and v is not None:
                E = 2.0 * (1.0 + v) * G
            if v is None:
                v = E / (2.0 * G) - 1.0 if E > 0.0 and G > 0.0 else 0.0
            elif E > 0.0 and G > 0.0 and abs(E / (2.0 * (1.0 + v)) / G - 1.0) > 5e-3:
                self.say("MAT1", "approximate", "E, G and nu do not belong together; E and nu are taken, G is left out",
                         c.line)
            a = c.get(5, 0.0)
            self._law(c, "MAT1", Material("isotropic", {"E": E, "nu": v}, density=c.get(4, 0.0),
                                          expansion=np.full(3, a) if a else np.zeros(0), reference=c.get(6, 0.0)))
        for c in self.of("MAT8"):
            E1, E2, v12, G12 = (c.get(k, 0.0) for k in (1, 2, 3, 4))
            G13, G23 = c.get(5, 0.0), c.get(6, 0.0)
            if not (G13 > 0.0 and G23 > 0.0):
                self.say("MAT8", "approximate", "rigid in transverse shear where G1Z or G2Z is empty: 1e4 times G12",
                         c.line)
            a = c.reals(8, 2)
            self._law(c, "MAT8", Material("lamina", {
                "E1": E1, "E2": E2, "nu12": v12, "G12": G12, "G13": G13 or 1e4 * G12, "G23": G23 or 1e4 * G12},
                density=c.get(7, 0.0), expansion=np.array([a[0], a[1], 0.0]) if a.any() else np.zeros(0),
                reference=c.get(10, 0.0)))
        for c in self.of("MAT9"):
            u = c.reals(1, 21)
            D = np.zeros((6, 6))
            D[np.triu_indices(6)] = u
            D = D + np.triu(D, 1).T
            k = [0, 1, 2, 4, 5, 3]                                              # there xx yy zz xy yz zx
            a = c.reals(23, 6)
            if a[3:].any():
                self.say("MAT9", "unsupported", "a temperature that shears", c.line)
            self._law(c, "MAT9", Material("anisotropic", matrix=D[np.ix_(k, k)], density=c.get(22, 0.0),
                                          expansion=a[:3] if a.any() else np.zeros(0), reference=c.get(29, 0.0)))

    def _law(self, c: Card, word: str, m: Material) -> None:
        number = c.whole(0)
        if number in self.law:
            raise BulkDataError(f"line {c.line}: {word} {number} is given twice")
        f = float(real_number(self.param.get("WTMASS") or "1.0"))
        self.law[number] = f"{word} {number}"
        self.material[self.law[number]] = replace(m, density=m.density * f)
        self.mass_factor = f

    def _lawful(self, number: int, c: Card) -> str:
        if number not in self.law:
            raise BulkDataError(f"line {c.line}: {c.name}: there is no material {number} that this reader takes in "
                                f"({', '.join(ELASTIC_CARDS)})")
        return self.law[number]

    def _heavier(self, name: str, more: float, what: str) -> str:
        """The material with ``more`` mass per volume, for mass that is not structural."""
        if not more:
            return name
        new = f"{name} with {what}"
        m = self.material[name]
        self.material[new] = replace(m, density=m.density + more * self.mass_factor)
        return new

    # ---------------------------------------------------------------------------------------- elements
    def _model(self) -> EngineeringModel:
        for c in self.of("PARAM"):
            self._parameter(c.fields[0].upper() if c.fields else "", c.get(1, "", str), c.line)
        self.said.findings = [f for f in self.said.findings if f.word != "PARAM"]
        self.mass_factor = 1.0
        self._nodes()
        self._materials()
        self.blocks: dict[tuple[str, str], list[tuple[int, list[int]]]] = {}
        self.sections: dict[str, tuple[SectionData, list[int]]] = {}
        self.axes: dict[str, Axes] = {}
        self.rigid: list[Rigid] = []
        self.equations: list[Equation] = []
        self.cell: dict[int, tuple[str, list[int]]] = {}
        self.next_element = 1 + max([c.whole(0, 0) for n, v in self.cards.items() if n[0] == "C" and n[:4] != "CORD"
                                     for c in v if c.fields and c.fields[0].isdigit()], default=0)
        self._solids()
        self._shells()
        self._members()
        self._springs()
        self._bodies()
        steps, warmth = self._steps()
        for n, cards in self.cards.items():
            for c in cards:
                if n in KNOWN_ONLY:
                    self.say(n, "unsupported", KNOWN_ONLY[n], c.line)
                elif n in SILENT_CARDS:
                    self.say(n, "supported", "no part of the model" + (f": {SILENT_CARDS[n]}" if SILENT_CARDS[n]
                                                                       else ""), c.line)
                elif n not in CARDS:
                    self.say(n, "unknown", "a card that this reader does not know", c.line)
        return self._together(steps, warmth)

    def _element(self, number: int, kind: str, asked: str, nodes: list[int], c: Card) -> None:
        if number in self.cell:
            raise BulkDataError(f"line {c.line}: {c.name} {number}: this number is taken")
        for v in nodes:
            if v not in self.row and all(v != k for k, _ in self.new_nodes):
                raise BulkDataError(f"line {c.line}: {c.name} {number}: there is no GRID {v}")
        self.cell[number] = (kind, nodes)
        self.blocks.setdefault((kind, asked), []).append((number, nodes))

    def _another_element(self) -> int:
        k = self.next_element
        self.next_element += 1
        return k

    def _put(self, name: str, make: Callable[[], SectionData], number: int) -> None:
        if name not in self.sections:
            self.sections[name] = (make(), [])
        self.sections[name][1].append(number)

    def _property(self, names: Sequence[str]) -> dict[int, Card]:
        out: dict[int, Card] = {}
        for c in self.of(*names):
            if c.whole(0) in out:
                raise BulkDataError(f"line {c.line}: {c.name} {c.whole(0)} is given twice")
            out[c.whole(0)] = c
        return out

    def _corners(self, c: Card, first: int) -> tuple[str, list[int]] | None:
        """Kind and nodes of an element, in the order of this library."""
        table = NASTRAN_CELLS[c.name]
        g = [c.whole(k, 0) for k in range(first, min(len(c.fields), first + max(table)))]
        while g and not g[-1]:
            g.pop()
        low = cell_kind(table[min(table)]).n_vertices
        if len(g) > low and not any(g[low:]):
            g = g[:low]
        n = next((v for v in sorted(table) if len(g) <= v), 0)
        if not n or 0 in g or len(g) < n:
            if n and len(g) >= low and 0 not in g[:low]:
                self.say(c.name, "unsupported", "some of the middle nodes are missing", c.line)
                return None
            raise BulkDataError(f"line {c.line}: {c.name} needs {' or '.join(map(str, sorted(table)))} nodes")
        kind = table[n]
        return kind, [g[k] for k in nastran_order(kind).tolist()]

    def _solids(self) -> None:
        p = self._property(("PSOLID",))
        for c in self.of("CTETRA", "CPENTA", "CHEXA", "CPYRAM"):
            got = self._corners(c, 2)
            if got is None:
                continue
            kind, nodes = got
            q = p.get(c.whole(1))
            if q is None:
                if any(x.whole(0, 0) == c.whole(1) for n in ("PLSOLID", "PCOMPS", "PCOMPLS", "PSLDN1")
                       for x in self.cards.get(n, [])):
                    continue
                raise BulkDataError(f"line {c.line}: {c.name}: there is no PSOLID {c.whole(1)}")
            e = c.whole(0)
            self._element(e, kind, f"{c.name}{len(nodes)}", nodes, c)
            if kind in ("H8", "W6", "P5"):
                self.say(c.name, "approximate", "of the first degree: Nastran has terms of its own against locking; "
                         "here bricks have incompatible modes, prisms and pyramids nothing", c.line)
            law = self._lawful(q.whole(1), q)
            system = q.whole(2, 0)

            def make(q: Card = q, law: str = law, system: int = system) -> SectionData:
                own = ""
                if self.material[law].kind == "anisotropic":
                    if system == -1:
                        self.say("PSOLID", "unsupported", "directions of the material along the element", q.line)
                    elif system:
                        own = self._named(system, q)
                if len(q.fields) > 6 and q.fields[6] not in ("", "SMECH"):
                    self.say("PSOLID", "unsupported", f"of the kind {q.fields[6]}", q.line)
                return SectionData("solid", f"PSOLID {q.whole(0)}", law, axes=own)
            self._put(f"PSOLID {q.whole(0)}", make, e)

    def _named(self, number: int, c: Card) -> str:
        """The name of a coordinate system in the model."""
        kind, o, R = self._find(number, c)
        name = f"CORD {number}"
        if kind == "spherical":
            self.say(c.name, "unsupported", "directions in a spherical system", c.line)
        self.axes[name] = Axes("cylindrical" if kind == "cylindrical" else "rectangular", o, R[0], R[2])
        return name

    # ---------------------------------------------------------------------------------------- shells
    def _shells(self) -> None:
        p = self._property(("PSHELL", "PCOMP", "PCOMPG"))
        for c in self.of(*SHELL_CARDS):
            got = self._corners(c, 2)
            if got is None:
                continue
            kind, nodes = got
            n = len(nodes)
            k = {4: 6, 3: 5, 8: 10, 6: 8}[n]                                      # where the direction of fibres stands
            corner = cell_kind(kind).n_vertices
            if n in (3, 4):
                way, off, thick = c.get(k, "", str), c.get(k + 1, 0.0), c.reals(10, corner, -1.0)
            elif n == 8:
                thick, way, off = c.reals(10, 4, -1.0), c.get(14, "", str), c.get(15, 0.0)
            else:
                way, off, thick = c.get(8, "", str), c.get(9, 0.0), c.reals(10, 3, -1.0)
            e, q = c.whole(0), p.get(c.whole(1, c.whole(0)))
            if q is None:
                raise BulkDataError(f"line {c.line}: {c.name}: there is no PSHELL or PCOMP {c.whole(1, c.whole(0))}")
            self._element(e, kind, c.name, nodes, c)
            self.say(c.name, "approximate", "a shell of its own kind: the same solution on fine meshes, not the same "
                     "numbers on this one", c.line)
            given = [t for t in thick.tolist() if t > 0.0]
            own = given[0] if given else 0.0
            if given and (len(given) < corner or np.ptp(given) > 1e-9 * own):
                self.say(c.name, "approximate", "a thickness that changes over the element: its mean", c.line)
                base = q.get(2, 0.0) if q.name == "PSHELL" else 0.0
                own = float(np.mean([t if t > 0.0 else base for t in thick.tolist()]))
            if q.name != "PSHELL" and given:
                self.say(c.name, "unsupported", "a thickness for a laminate", c.line)
            key = f"{q.name} {q.whole(0)}"
            if own and q.name == "PSHELL" and abs(own / q.get(2, own) - 1.0) > 1e-12:
                key += f", t = {own:.9g}"
            if off:
                key += f", offset {off:.9g}"
            system, name = None, ""
            if q.name != "PSHELL" or self.material[self._lawful(q.whole(1), q)].kind != "isotropic":
                system, name = self._fibres(c, way, nodes)
                key += f", {name}"
            made = key

            def make(q: Card = q, own: float = own, off: float = off, name: str = name,
                     made: str = made) -> SectionData:
                s = self._wall(q, own if own and q.name == "PSHELL" else 0.0)
                return replace(s, elements=made, offset=s.offset + off, axes=name)
            if system is not None:
                self.axes[name] = system
            self._put(key, make, e)

    def _fibres(self, c: Card, way: str, nodes: list[int]) -> tuple[Axes | None, str]:
        """Direction 1 of a shell: the x axis of a system, or an angle from the first side."""
        if way and "." not in way and not re.search(r"\d[+-]\d", way):
            number = int(way)
            if number:
                return None, self._named(number, c)
            self.axes["CORD 0"] = Axes()
            return None, "CORD 0"
        P = np.array([self.at(v, c) for v in nodes[:4 if len(nodes) in (4, 8) else 3]])
        n = np.cross(P[2] - P[0], P[3] - P[1]) if len(P) == 4 else np.cross(P[1] - P[0], P[2] - P[0])
        n = n / np.linalg.norm(n)
        x = P[1] - P[0]
        x = x - (x @ n) * n
        x = x / np.linalg.norm(x)
        a = math.radians(real_number(way)) if way else 0.0
        x = math.cos(a) * x + math.sin(a) * np.cross(n, x)
        for name, s in self.axes.items():
            if name.startswith("fibres") and np.abs(s.x - x).max() < 1e-9 and np.abs(s.z - n).max() < 1e-9:
                return s, name
        return Axes("rectangular", np.zeros(3), x, n), f"fibres {sum(v.startswith('fibres') for v in self.axes) + 1}"

    def _wall(self, q: Card, thickness: float) -> SectionData:
        if q.name == "PSHELL":
            t = thickness or q.get(2)
            first, second, third = q.whole(1, 0), q.whole(3, 0), q.whole(5, 0)
            if not first:
                self.say("PSHELL", "unsupported", "a wall without a membrane (MID1 is empty)", q.line)
                first = second or third
            if second not in (first, 0) or q.whole(10, 0):
                self.say("PSHELL", "unsupported", "other materials for bending or for the coupling (MID2, MID4)",
                         q.line)
            if abs(q.get(4, 1.0) - 1.0) > 1e-9:
                self.say("PSHELL", "unsupported", "a bending stiffness beside t^3/12", q.line)
            law = self._heavier(self._lawful(first, q), q.get(7, 0.0) / t, f"NSM of PSHELL {q.whole(0)}")
            if not second:
                return SectionData("membrane", "", law, thickness=t)
            if not third:
                self.say("PSHELL", "approximate", "rigid in transverse shear there (MID3 is empty), 5/6 G t here",
                         q.line)
            elif abs(q.get(6, 5.0 / 6.0) - 5.0 / 6.0) > 1e-5:
                self.say("PSHELL", "approximate", "another shear thickness than 5/6 t, which is taken here", q.line)
            return SectionData("shell", "", law, thickness=t)
        layers: list[PlyData] = []
        ply = q.name == "PCOMPG"
        step, k = (8, 8) if ply else (4, 8)
        mid, t = 0, 0.0
        while k < len(q.fields):
            f = k + ply
            if any(q.fields[f:f + 3]):
                mid, t = q.whole(f, mid), q.get(f + 1, t)
                layers.append(PlyData(self._lawful(mid, q), t, q.get(f + 2, 0.0)))
            k += step
        if not layers or not all(y.thickness > 0.0 for y in layers):
            raise BulkDataError(f"line {q.line}: {q.name} {q.whole(0)}: plies need a material and a thickness")
        how = q.get(7, "", str).upper() if len(q.fields) > 7 else ""
        if how == "SYM":
            layers = layers + layers[::-1]
        elif how in ("MEM", "BEND", "SMEAR", "SMCORE"):
            self.say(q.name, "unsupported", f"a laminate with LAM = {how}", q.line)
        total = sum(y.thickness for y in layers)
        more = q.get(2, 0.0)
        if more:
            layers = [replace(y, material=self._heavier(y.material, more / total, f"NSM of {q.name} {q.whole(0)}"))
                      for y in layers]
        low = q.get(1, -0.5 * total)
        return SectionData("shell", "", offset=low + 0.5 * total, layers=layers)

    # ---------------------------------------------------------------------------------------- bars and beams
    def _members(self) -> None:
        rods = self._property(("PROD", "PTUBE"))
        for c in self.of("CROD", "CTUBE", "CONROD"):
            e = c.whole(0)
            if c.name == "CONROD":
                ends, q, law = [c.whole(1), c.whole(2)], c, self._lawful(c.whole(3), c)
                A, J, nsm = c.get(4), c.get(5, 0.0), c.get(7, 0.0)
            else:
                ends = [c.whole(2), c.whole(3)]
                found = rods.get(c.whole(1, e))
                if found is None:
                    raise BulkDataError(f"line {c.line}: {c.name}: there is no property {c.whole(1, e)}")
                q, law = found, self._lawful(found.whole(1), found)
                if q.name == "PTUBE":
                    b = Section.tube(q.get(2), q.get(3, 0.0) or None)
                    A, J, nsm = b.A, b.J, q.get(4, 0.0)
                    if len(q.fields) > 5 and q.fields[5] and abs(q.get(5) / q.get(2) - 1.0) > 1e-9:
                        self.say("PTUBE", "unsupported", "two diameters", q.line)
                else:
                    A, J, nsm = q.get(2), q.get(3, 0.0), q.get(5, 0.0)
            law = self._heavier(law, nsm / A, f"NSM of {q.name} {q.whole(0)}")
            self._element(e, "L2", c.name, ends, c)
            key = f"{q.name} {q.whole(0)}"
            self._put(key, partial(SectionData, "bar", key, law, values={"A": A}), e)
            if J > 0.0:
                self._torsion(c, ends, J, law)
        self._bent()

    def _torsion(self, c: Card, ends: list[int], J: float, law: str) -> None:
        """Rods of Nastran resist a twist, too."""
        a, b = (self.at(v, c) for v in ends)
        m = self.material[law]
        k = m.values["E"] / (2.0 * (1.0 + m.values["nu"])) * J / float(np.linalg.norm(b - a))
        self._spring(ends, {"k3": k}, b - a, f"twist of {c.name} {c.whole(0)}")

    def _spring(self, ends: list[int], values: dict[str, float], along: np.ndarray, name: str,
                up: np.ndarray | None = None) -> None:
        """A spring between nodes in directions of its own: x along a vector."""
        x = along / np.linalg.norm(along)
        z = np.cross(x, up if up is not None else np.eye(3)[int(np.argmin(np.abs(x)))])
        z = z / np.linalg.norm(z)
        self.axes[name] = Axes("rectangular", np.zeros(3), x, z)
        e = self._another_element()
        self.cell[e] = ("L2" if len(ends) == 2 else "V1", ends)
        self.blocks.setdefault((self.cell[e][0], ""), []).append((e, ends))
        self._put(name, lambda: SectionData("spring", name, axes=name, values=values), e)

    def _bent(self) -> None:
        preset = {c.name: c for c in self.of("BAROR", "BEAMOR")}
        bars = {"CBAR": self._property(("PBAR", "PBARL")), "CBEAM": self._property(("PBEAM", "PBEAML"))}
        for c in self.of("CBAR", "CBEAM"):
            d = preset.get({"CBAR": "BAROR", "CBEAM": "BEAMOR"}[c.name])
            f = list(c.fields) + [""] * (16 - len(c.fields))
            if d is not None:
                for k in (1, 4, 5, 6):
                    f[k] = f[k] or (d.fields[k] if len(d.fields) > k else "")
            c = replace(c, fields=tuple(f))
            e = c.whole(0)
            q = bars[c.name].get(c.whole(1, e))
            if q is None:
                raise BulkDataError(f"line {c.line}: {c.name}: there is no property {c.whole(1, e)}")
            ends = [c.whole(2), c.whole(3)]
            a, b = (self.at(v, c) for v in ends)
            way = f[7].upper() or "GGG"                                    # directions of the vector and of the offsets
            if not re.fullmatch(r"[GB][GO][GO]", way):
                self.say(c.name, "unsupported", f"offsets or a twist in other directions ({way})", c.line)
                way = "GGG"
            if re.fullmatch(r"\d+", f[4]) and not f[5] and not f[6]:
                up = self.at(int(f[4]), c) - a
            else:
                R = self._own_axes(ends[0]) if way[0] == "G" else None
                up = c.reals(4, 3) if R is None else R.T @ c.reals(4, 3)
            if c.fields[8] or c.fields[9]:
                self.say(c.name, "unsupported", "ends that are released (PA, PB)", c.line)
            for i, v in enumerate(ends):
                w = c.reals(10 + 3 * i, 3)
                if w.any():
                    if way[1 + i] == "O":                                       # along the line between the two nodes
                        ex = (b - a) / np.linalg.norm(b - a)
                        ez = np.cross(ex, up)
                        ez = ez / np.linalg.norm(ez)
                        R = np.stack([ex, np.cross(ez, ex), ez])
                    else:
                        R = self._own_axes(v)
                    w = w if R is None else R.T @ w
                    new = self._another_node(self.at(v, c) + w)
                    self.rigid.append(Rigid(v, np.array([new])))
                    ends[i] = new
                    self.say(f"{c.name} offsets", "supported", "ends beside their nodes get nodes that follow rigidly",
                             c.line)
            along = {k: x for k, x in self.new_nodes}
            pa, pb = (along.get(v, x) for v, x in zip(ends, (a, b), strict=True))
            x = pb - pa
            if not np.linalg.norm(np.cross(x, up)) > 1e-9 * np.linalg.norm(x) * max(float(np.linalg.norm(up)), 1e-300):
                raise BulkDataError(f"line {c.line}: {c.name} {e}: its direction vector is along the bar")
            self._element(e, "L2", c.name, ends, c)
            y = up - (up @ x) / (x @ x) * x
            y = y / np.linalg.norm(y)
            key = f"{q.name} {q.whole(0)}, y = {', '.join(f'{v + 0.0:.6g}' for v in np.round(y, 9))}"
            self._put(key, partial(self._bar_section, q, key, y), e)

    def _bar_section(self, q: Card, name: str, y: np.ndarray) -> SectionData:
        return replace(self._profile(q), elements=name, up=y)

    def _profile(self, q: Card) -> SectionData:
        """The numbers of a bar: I1 = ∫y² in the plane of its direction vector, I2 = ∫z²."""
        law, nsm, near = self._lawful(q.whole(1), q), 0.0, ""
        if q.name == "PBAR":
            v = {"A": q.get(2), "Iz": q.get(3, 0.0), "Iy": q.get(4, 0.0), "J": q.get(5, 0.0), "Iyz": q.get(18, 0.0)}
            nsm = q.get(6, 0.0)
            k1, k2 = q.get(16, 0.0), q.get(17, 0.0)
            v |= {"ky": k1 or RIGID_IN_SHEAR, "kz": k2 or RIGID_IN_SHEAR}
        elif q.name == "PBEAM":
            v = {"A": q.get(2), "Iz": q.get(3), "Iy": q.get(4), "Iyz": q.get(5, 0.0), "J": q.get(6, 0.0)}
            nsm, k = q.get(7, 0.0), 16
            while k < len(q.fields) and q.fields[k].upper() in ("YES", "YESA", "NO"):
                other = [q.get(k + 2 + i, w) for i, w in enumerate((v["A"], v["Iz"], v["Iy"], v["Iyz"], v["J"], nsm))]
                if not np.allclose(other, [v["A"], v["Iz"], v["Iy"], v["Iyz"], v["J"], nsm], rtol=1e-3):
                    self.say("PBEAM", "unsupported", "a section that changes along the beam", q.line)
                k += 16 if q.fields[k].upper() == "YES" else 8
            v |= {"ky": q.get(k, 1.0) or RIGID_IN_SHEAR, "kz": q.get(k + 1, 1.0) or RIGID_IN_SHEAR}
            last = [q.get(i, 0.0) for i in range(k + 2, k + 16)]                       # S1 S2 NSI CW, M N at both ends
            if any(last[2:4]) or any(last[6:10]):
                self.say("PBEAM", "unsupported", "mass beside the axis that is not structural (NSI, M)", q.line)
            if any(last[4:6]):
                self.say("PBEAM", "approximate", "warping: it is free there, too, as long as the beams have no scalar "
                         "points for it, and is left out here", q.line)
            if any(last[10:14]):                                             # the axis is the line of the shear centres
                if not np.allclose(last[10:12], last[12:14]):
                    self.say("PBEAM", "unsupported", "a section that changes along the beam", q.line)
                v |= {"cy": last[10], "cz": last[11], "sy": 0.0, "sz": 0.0}
        else:
            kind = q.get(3, "", str).upper()
            d = [q.get(i, 0.0) for i in range(8, len(q.fields))]
            shape = {"ROD": "rod", "TUBE": "tube", "BAR": "rectangle", "BOX": "box"}.get(kind, "")
            need = {"ROD": 1, "TUBE": 2, "BAR": 2, "BOX": 4, "TUBE2": 2}.get(kind, 0)
            pieces = section_rectangles(kind, d + [0.0] * 6)
            count = need or {"I": 6, "I1": 4, "T": 4, "CHAN": 4, "Z": 4, "L": 4}.get(kind, 0)
            nsm = d[count] if len(d) > count else 0.0
            if q.name == "PBEAML" and len(d) > count + 1:
                self.say("PBEAML", "unsupported", "stations along the beam", q.line)
            if shape == "box" and abs(d[2] - d[3]) > 1e-9 * d[2]:
                b, h, s, t = d[:4]
                pieces, shape = [(-h / 2, h / 2, -b / 2, -b / 2 + t), (-h / 2, h / 2, b / 2 - t, b / 2),
                                 (-h / 2, -h / 2 + s, -b / 2 + t, b / 2 - t), (h / 2 - s, h / 2, -b / 2 + t,
                                                                               b / 2 - t)], ""
                v = numbers_of_rectangles(pieces) | {
                    "J": 2.0 * s * t * ((b - t) * (h - s)) ** 2 / ((b - t) * t + (h - s) * s)}
                near = "torsion of a thin closed wall"
            elif shape or kind == "TUBE2":
                size = {"rod": lambda: Section.tube(2.0 * d[0]), "rectangle": lambda: Section.rectangle(d[0], d[1]),
                        "box": lambda: Section.box(d[0], d[1], d[2]), "tube": lambda: Section.tube(2.0 * d[0],
                                                                                                   d[0] - d[1]),
                        "": lambda: Section.tube(2.0 * d[0], d[1])}[shape]()
                v = {"A": size.A, "Iz": size.Iz, "Iy": size.Iy, "J": size.J, "ky": size.ky, "kz": size.kz}
                near = "torsion and shear by this library's formulas"
            elif pieces:
                v = numbers_of_rectangles(pieces)
                near = "torsion of open rectangles, no difference between the centres of shear and of the area"
            else:
                self.say(q.name, "unsupported", f"a section of the kind {kind or '?'}", q.line)
                v = {"A": 1.0, "Iy": 1.0, "Iz": 1.0, "J": 1.0}
            if near:
                self.say(q.name, "approximate", near, q.line)
        if not (v["Iy"] > 0.0 and v["Iz"] > 0.0 and v["J"] > 0.0):
            least = 1e-6 * min((x for x in (v["Iy"], v["Iz"], v["J"]) if x > 0.0), default=1e-6 * v["A"] ** 2)
            self.say(q.name, "approximate", "a stiffness that is empty is 1e-6 of the least one that is given", q.line)
            v |= {k: v[k] if v[k] > 0.0 else least for k in ("Iy", "Iz", "J")}
        law = self._heavier(law, nsm / v["A"], f"NSM of {q.name} {q.whole(0)}")
        return SectionData("beam", "", law, values={k: x for k, x in v.items() if x or k in ("A", "Iy", "Iz", "J", "sy",
                                                                                         "sz")})

    # ---------------------------------------------------------------------------------------- points
    def _springs(self) -> None:
        p = self._property(("PELAS",)) if False else {}
        for c in self.of("PELAS"):                                                          # two of them on one card
            for k in range(0, len(c.fields), 4):
                if c.fields[k]:
                    p[c.whole(k)] = c.get(k + 1)
        for c in self.of("CELAS1", "CELAS2"):
            e, first = c.whole(0), c.name == "CELAS1"
            if first and c.whole(1, e) not in p:
                raise BulkDataError(f"line {c.line}: CELAS1: there is no PELAS {c.whole(1, e)}")
            k = p[c.whole(1, e)] if first else c.get(1)
            ends = [(c.whole(2 + 2 * i, 0), c.whole(3 + 2 * i, 0) - 1) for i in range(2)]
            held = [v for v in ends if v[0]]
            if not held or any(v[1] < 0 for v in held):
                self.say(c.name, "unsupported", "a scalar point", c.line)
                continue
            values = {"k": k, "component": float(held[0][1])}
            if len(held) == 2:
                values["other"] = float(held[1][1])
            self._element(e, "L2" if len(held) == 2 else "V1", c.name, [v[0] for v in held], c)
            key = f"{c.name} {e}"
            self._put(key, partial(SectionData, "spring", key, values=values), e)
        self._bushes()
        for c in self.of("CONM2"):
            e, g, system = c.whole(0), c.whole(1), c.whole(2, 0)
            x, off = self.at(g, c), c.reals(4, 3)
            I = c.reals(8, 6)                                                             # 11, 21, 22, 31, 32, 33
            if system == -1:
                off, system = off - x, 0
            R = np.eye(3) if not system else self._find(system, c) and self.directions(system, x)
            J = np.array([[I[0], -I[1], -I[3]], [-I[1], I[2], -I[4]], [-I[3], -I[4], I[5]]])
            J, off = R.T @ J @ R, R.T @ off
            if off.any():
                new = self._another_node(x + off)
                self.rigid.append(Rigid(g, np.array([new])))
                self.say("CONM2", "supported", "beside its node: a node of its own that follows rigidly", c.line)
                g = new
            f = self.mass_factor
            v = {"m": f * c.get(3), "Ixx": f * J[0, 0], "Iyy": f * J[1, 1], "Izz": f * J[2, 2], "Ixy": f * J[0, 1],
                 "Ixz": f * J[0, 2], "Iyz": f * J[1, 2]}
            self._element(e, "V1", "CONM2", [g], c)
            key, v = f"CONM2 {e}", {k: float(q) for k, q in v.items() if q or k == "m"}
            self._put(key, partial(SectionData, "mass", key, values=v), e)

    def _bushes(self) -> None:
        p = {}
        for c in self.of("PBUSH"):
            k, stiff = 1, None
            while k < len(c.fields):
                word = c.fields[k].upper()
                if word == "K":
                    stiff = c.reals(k + 1, 6)
                elif word in ("B", "GE") and c.reals(k + 1, 6).any():
                    self.say("PBUSH", "supported", "its damping: statics and free vibration do not have any", c.line)
                elif word == "M":
                    self.say("PBUSH", "unsupported", "mass in a bush", c.line)
                k += 8
            p[c.whole(0)] = np.zeros(6) if stiff is None else stiff
        for c in self.of("CBUSH"):
            e, f = c.whole(0), [*c.fields, *[""] * (16 - len(c.fields))]
            c = replace(c, fields=tuple(f))
            if c.whole(1, e) not in p:
                raise BulkDataError(f"line {c.line}: CBUSH: there is no PBUSH {c.whole(1, e)}")
            K = p[c.whole(1, e)]
            ends = [v for v in (c.whole(2), c.whole(3, 0)) if v]
            P = [self.at(v, c) for v in ends]
            length = float(np.linalg.norm(P[1] - P[0])) if len(P) == 2 else 0.0
            x = P[1] - P[0] if len(P) == 2 else np.zeros(3)
            if f[7]:                                                                              # a system
                D = self.directions(c.whole(7), P[0]) if self._find(c.whole(7), c) else np.eye(3)
            elif length > 0.0:
                if re.fullmatch(r"\d+", f[4]) and not f[5] and not f[6]:
                    up = self.at(int(f[4]), c) - P[0]
                elif f[4] or f[5] or f[6]:
                    R = self._own_axes(ends[0])
                    up = c.reals(4, 3) if R is None else R.T @ c.reals(4, 3)
                elif (K[[1, 2, 4, 5]] == 0.0).all():
                    up = np.eye(3)[int(np.argmin(np.abs(x)))]
                else:
                    raise BulkDataError(f"line {c.line}: CBUSH {e}: directions are needed (X, G0 or CID)")
                ex = x / length
                z = np.cross(ex, up)
                z = z / np.linalg.norm(z)
                D = np.stack([ex, np.cross(z, ex), z])
            else:
                raise BulkDataError(f"line {c.line}: CBUSH {e}: nodes at one place need a coordinate system")
            if c.whole(9, -1) >= 0 or c.reals(10, 3).any():
                self.say("CBUSH", "unsupported", "a place that is given by a system (OCID)", c.line)
            if length > 0.0 and len(ends) == 2 and K[[1, 2, 4, 5]].any():
                mid = P[0] + c.get(8, 0.5) * x
                new = [self._another_node(mid), self._another_node(mid)]
                self.rigid += [Rigid(v, np.array([w])) for v, w in zip(ends, new, strict=True)]
                self.say("CBUSH", "supported", "with a length: two nodes at its place that follow the ends rigidly",
                         c.line)
                ends = new
            key = f"CBUSH {e}"
            self._element(e, "L2" if len(ends) == 2 else "V1", "CBUSH", ends, c)
            self.axes[key] = Axes("rectangular", np.zeros(3), D[0], D[2])
            v = {f"k{i}": float(k) for i, k in enumerate(K) if k}
            self._put(key, partial(SectionData, "spring", key, axes=key, values=v), e)

    def _bodies(self) -> None:
        for c in self.of("RBE2"):
            lead, comp = c.whole(1), component_digits(c.get(2, "", str), c)
            f = [v for v in c.fields[3:] if v]
            if f and re.search(r"[.]|\d[+-]\d", f[-1]):
                if real_number(f[-1]):
                    self.say("RBE2", "unsupported", "a rigid body that grows with the temperature", c.line)
                f = f[:-1]
            nodes = self._list(f, c)
            for v in (lead, *nodes):
                self.node(v, c)
            self._turned(c, nodes, comp)
            self.rigid.append(Rigid(lead, np.array(nodes), comp))
        for c in self.of("RBAR"):
            a, b = c.whole(1), c.whole(2)
            na, nb, ma, mb = (component_digits(c.get(k, "", str), c) for k in (3, 4, 5, 6))
            six = tuple(range(6))
            if na == six and not nb:
                self.rigid.append(Rigid(a, np.array([b]), mb or six))
            elif nb == six and not na:
                self.rigid.append(Rigid(b, np.array([a]), ma or six))
            else:
                self.say("RBAR", "unsupported", "a bar led by both of its ends", c.line)
        for c in self.of("RBE3"):
            lead, comp = c.whole(2), component_digits(c.get(3, "", str), c)
            among: list[int] = []
            weights: list[float] = []
            k, w, g = 4, 0.0, c.fields
            while k < len(g):
                if g[k].upper() in ("UM", "ALPHA"):
                    if g[k].upper() == "UM" or real_number(g[k + 1] if k + 1 < len(g) else "0"):
                        self.say("RBE3", "unsupported", g[k].upper(), c.line)
                    break
                if not g[k]:
                    k += 1
                elif re.search(r"[.]|\d[+-]\d", g[k]):
                    w, part = real_number(g[k]), component_digits(g[k + 1], c)
                    if part[:3] != (0, 1, 2):
                        self.say("RBE3", "unsupported", "a mean of single components", c.line)
                    elif len(part) > 3:
                        self.say("RBE3", "approximate", "rotations of the nodes count there, only their displacements "
                                 "here", c.line)
                    k += 2
                else:
                    among.append(int(g[k]))
                    weights.append(w)
                    k += 1
            for v in (lead, *among):
                self.node(v, c)
            self._turned(c, [lead], comp)
            self.rigid.append(Rigid(lead, np.array(among), comp, "mean", np.array(weights)))

    def _turned(self, c: Card, nodes: Sequence[int], comp: tuple[int, ...]) -> None:
        """The components of a rigid element belong to the directions of its nodes."""
        whole = all(len([v for v in comp if v // 3 == k]) in (0, 3) for k in (0, 1))
        if not whole and any(self.move[self.row[v]] > 0 for v in nodes):
            self.say(c.name, "unsupported", "single components of nodes with directions of their own", c.line)

    def _list(self, fields: Sequence[str], c: Card) -> list[int]:
        """Whole numbers with THRU and BY; those that do not exist in a range are left out."""
        out: list[int] = []
        f, i = [v.upper() for v in fields if v], 0
        while i < len(f):
            try:
                if i + 2 < len(f) and f[i + 1] == "THRU":
                    step = int(f[i + 4]) if i + 4 < len(f) and f[i + 3] == "BY" else 1
                    out += list(range(int(f[i]), int(f[i + 2]) + 1, step))
                    i += 5 if step != 1 or i + 3 < len(f) and f[i + 3] == "BY" else 3
                else:
                    out.append(int(f[i]))
                    i += 1
            except ValueError:
                raise BulkDataError(f"line {c.line}: {c.name}: {f[i]!r} in a list of numbers") from None
        return out

    # ---------------------------------------------------------------------------------------- conditions and loads
    def _held(self) -> dict[int, list[Held]]:
        out: dict[int, list[Held]] = {}

        def put(sid: int, nodes: Sequence[int], comp: tuple[int, ...], value: float) -> None:
            n = [v for v in nodes if v in self.row]
            if n and comp:
                out.setdefault(sid, []).append(Held(np.repeat(n, len(comp)), np.tile(comp, len(n)),
                                                    np.full(len(n) * len(comp), value)))
        for c in self.of("SPC1"):
            put(c.whole(0), self._list(c.fields[2:], c), component_digits(c.get(1, "0", str), c), 0.0)
        for c in self.of("SPC"):
            for k in (1, 4):
                if len(c.fields) > k and c.fields[k]:
                    self.node(c.whole(k), c)
                    put(c.whole(0), [c.whole(k)], component_digits(c.get(k + 1, "0", str), c), c.get(k + 2, 0.0))
        for c in self.of("SPCADD"):
            out[c.whole(0)] = [h for s in self._list(c.fields[1:], c) for h in out.get(s, [])]
        return {k: _joined(v) for k, v in out.items()}

    def _multi(self) -> dict[int, list[Equation]]:
        out: dict[int, list[Equation]] = {}
        for c in self.of("MPC"):
            rows = []
            for k in range(1, len(c.fields), 8):
                for j in (k, k + 3):
                    if j < len(c.fields) and c.fields[j]:
                        rows.append((c.whole(j), max(c.whole(j + 1, 0) - 1, 0), c.get(j + 2)))
            for v, _, _ in rows:
                self.node(v, c)
            n, comp, f = (np.array(v) for v in zip(*rows, strict=True))
            out.setdefault(c.whole(0), []).append(Equation(n, comp, f))
        for c in self.of("MPCADD"):
            out[c.whole(0)] = [e for s in self._list(c.fields[1:], c) for e in out.get(s, [])]
        return out

    def _to_node(self, number: int, F: np.ndarray) -> np.ndarray:
        """Force and moment in global axes, in the directions of the node."""
        R = self._own_axes(number)
        return F if R is None else np.concatenate([R @ F[:3], R @ F[3:]])

    def _loads(self) -> dict[int, list[LoadData]]:
        out: dict[int, list[LoadData]] = {}
        point: dict[int, dict[int, np.ndarray]] = {}

        def push(sid: int, node: int, f: np.ndarray, moment: bool = False) -> None:
            v = np.concatenate([np.zeros(3), f]) if moment else f if len(f) == 6 else np.concatenate([f, np.zeros(3)])
            d = point.setdefault(sid, {})
            d[node] = d.get(node, np.zeros(6)) + self._to_node(node, v)
        for c in self.of("FORCE", "MOMENT"):
            x, system = self.at(c.whole(1), c), c.whole(2, 0)
            self._find(system, c)
            push(c.whole(0), c.whole(1), self.directions(system, x).T @ (c.get(3) * c.reals(4, 3)), c.name == "MOMENT")
        for c in self.of("FORCE1", "MOMENT1"):
            d = self.at(c.whole(4), c) - self.at(c.whole(3), c)
            push(c.whole(0), c.whole(1), c.get(2) * d / np.linalg.norm(d), c.name == "MOMENT1")
        for c in self.of("FORCE2", "MOMENT2"):
            d = np.cross(self.at(c.whole(4), c) - self.at(c.whole(3), c), self.at(c.whole(6), c) - self.at(c.whole(5),
                                                                                                           c))
            push(c.whole(0), c.whole(1), c.get(2) * d / np.linalg.norm(d), c.name == "MOMENT2")
        for c in self.of("PLOAD2"):
            for e in self._list(c.fields[2:], c):
                if e in self.cell:
                    self._press(out, push, c, e, np.full(4, c.get(1)), None, None)
        for c in self.of("PLOAD4"):
            self._pressure(out, push, c)
        for c in self.of("PLOAD1"):
            self._along(out, push, c)
        for c in self.of("GRAV"):
            self._find(c.whole(1, 0), c)
            g = self.directions(c.whole(1, 0), np.zeros(3)).T @ c.reals(3, 3) * c.get(2)
            out.setdefault(c.whole(0), []).append(LoadData("gravity", values=g[None]))
        for c in self.of("RFORCE"):
            g, system = c.whole(1, 0), c.whole(2, 0)
            o = self.at(g, c) if g else np.zeros(3)
            w = self.directions(system, o).T @ c.reals(4, 3) * c.get(3) * 2.0 * math.pi
            if c.get(8, 0.0):
                self.say("RFORCE", "unsupported", "a rotation that gets faster", c.line)
            size = float(np.linalg.norm(w))
            if size:
                out.setdefault(c.whole(0), []).append(LoadData("spin", values=np.concatenate([[size ** 2], o,
                                                                                              w / size])[
                    None]))
        for c in self.of("SPCD"):
            for k in (1, 4):
                if len(c.fields) > k and c.fields[k]:
                    self.moved.setdefault(c.whole(0), []).append((c.whole(k), component_digits(c.get(k + 1, "0", str),
                                                                                               c),
                                                                  c.get(k + 2)))
        for sid, d in point.items():
            out.setdefault(sid, []).append(LoadData("force", np.array(list(d)), values=np.array(list(d.values()))))
        return out

    def _face(self, c: Card, e: int, g: list[int]) -> int:
        """Side of a solid with a node, and the one opposite to it on a face of four, or not on it for a tetrahedron."""
        kind, nodes = self.cell[e]
        n = cell_kind(kind).n_vertices
        for i, (_, local) in enumerate(faces(kind)):
            at = [nodes[k] for k in list(local) if k < n]
            if g[0] not in at:
                continue
            if len(at) == 4 and g[1] and g[1] in at and at.index(g[1]) == (at.index(g[0]) + 2) % 4:
                return i
            if len(at) == 3 and (n == 4 and g[1] not in at or n != 4 and not g[1]):
                return i
        raise BulkDataError(f"line {c.line}: PLOAD4: element {e} has no side with the nodes {g[0]}, {g[1] or 'none'}")

    def _pressure(self, out: dict[int, list[LoadData]], push: Any, c: Card) -> None:
        f = list(c.fields) + [""] * (16 - len(c.fields))
        c = replace(c, fields=tuple(f))
        p = np.array([c.get(2, 0.0), *(c.get(k, c.get(2, 0.0)) for k in (3, 4, 5))])
        many = f[6].upper() == "THRU"
        elements = self._list([f[1], "THRU", f[7]], c) if many else [c.whole(1)]
        if f[14].upper() not in ("", "SURF") or f[15].upper() not in ("", "NORM"):
            self.say("PLOAD4", "unsupported", f"loads along edges or tangents ({f[14]} {f[15]})", c.line)
            return
        system, v = c.whole(8, 0), c.reals(9, 3)
        way = v / np.linalg.norm(v) if v.any() else None
        self._find(system, c)
        for e in elements:
            if e not in self.cell:
                if not many:
                    self.say("PLOAD4", "unsupported", "on an element that is left out", c.line)
                continue
            side = None
            if cell_kind(self.cell[e][0]).dim == 3:
                if many:
                    raise BulkDataError(f"line {c.line}: PLOAD4 with THRU is for shells")
                side = self._face(c, e, [c.whole(6), c.whole(7, 0)])
            self._press(out, push, c, e, p, side, None if way is None else self.directions(
                system, self.X[self.row[self.cell[e][1][0]]]).T @ way)

    def _press(self, out: dict[int, list[LoadData]], push: Any, c: Card, e: int, p: np.ndarray, side: int | None,
               way: np.ndarray | None) -> None:
        """A pressure on a shell along its normal or on a side of a solid against it, or along ``way``; values at the
        corners."""
        kind, nodes = self.cell[e]
        if cell_kind(kind).dim < 2:
            raise BulkDataError(f"line {c.line}: {c.name}: element {e} is no shell and no solid")
        sid, solid = c.whole(0), side is not None
        if solid:
            name, local = faces(kind)[int(side or 0)]
            at = [nodes[k] for k in list(local)]
            first = at.index(c.whole(6))
        else:
            name, at, first = kind, nodes, 0
        n = cell_kind(name).n_vertices
        if np.ptp(p[:n]) <= 1e-12 * max(float(np.abs(p).max()), 1e-300):
            i = int(side) if side is not None else 1
            if way is None:
                out.setdefault(sid, []).append(LoadData("pressure", elements=np.array([e]), sides=np.array([i]),
                                                    values=np.array([p[0]])))
            else:
                out.setdefault(sid, []).append(LoadData("traction", elements=np.array([e]), sides=np.array([i]),
                                                    values=(p[0] * way)[None]))
            return
        ref, X = cell_kind(name), np.array([self.at(v, c) for v in at])
        corner = cell_kind(name[0] + str(n))
        order = [(j - first) % n for j in range(n)]                                   # the values run from the node G1
        q = rule(ref.cell, 4)
        N, dN, C = ref.shape(q.points), ref.grad(q.points), corner.shape(q.points)
        J = np.einsum("qna,ni->qai", dN, X)
        area = np.cross(J[:, 0], J[:, 1])
        size = q.weights * (C @ p[order])
        f = area if way is None else np.linalg.norm(area, axis=1)[:, None] * way
        if solid and way is None:                                                     # against the side: into the solid
            inside = np.mean([self.at(v, c) for v in nodes], axis=0) - X.mean(axis=0)
            f = f * (1.0 if area.mean(axis=0) @ inside > 0 else -1.0)
        for v, F in zip(at, np.einsum("qn,q,qi->ni", N, size, f), strict=True):
            push(sid, v, F)
        self.say(c.name, "supported",
                 "a pressure that varies over a side: the forces at its nodes that do the same work",
                 c.line)

    def _along(self, out: dict[int, list[LoadData]], push: Any, c: Card) -> None:
        """PLOAD1: along a bar."""
        e, word, scale = c.whole(1), c.get(2, "", str).upper(), c.get(3, "LE", str).upper()
        if e not in self.cell or not re.fullmatch(r"[FM][XYZ]E?", word) or scale not in ("LE", "FR", "LEPR", "FRPR"):
            self.say("PLOAD1", "unsupported", "on an element that is left out, or of another kind", c.line)
            return
        ends = self.cell[e][1]
        new = dict(self.new_nodes)
        a, b = (new[v] if v in new else self.at(v, c) for v in ends)
        L = float(np.linalg.norm(b - a))
        x = (b - a) / L
        s = next(s for s, ids in self.sections.values() if e in ids)
        z = np.cross(x, s.up)
        z = z / np.linalg.norm(z)
        D = np.stack([x, np.cross(z, x), z]) if word[-1] == "E" else np.eye(3)
        d = D["XYZ".index(word[1])]
        x1, p1 = c.get(4, 0.0), c.get(5)
        x2 = c.get(6, x1)
        p2 = c.get(7, 0.0)                                                      # an empty P2 is zero
        if scale[:2] == "LE":
            x1, x2 = x1 / L, x2 / L
        point = x2 <= x1 + 1e-12
        shorter = float(np.linalg.norm(np.cross(x,
                                                d))) if scale.endswith("PR") and word[0] == "F" and not point else 1.0
        if word[0] == "F" and not point and x1 <= 1e-9 and x2 >= 1 - 1e-9 and abs(p1 - p2) <= 1e-12 * abs(p1):
            out.setdefault(c.whole(0), []).append(LoadData("traction", elements=np.array([e]), sides=np.zeros(1,
                                                                                                              np.int64),
                                                       values=(p1 * shorter * d)[None]))
            return
        g, w = np.polynomial.legendre.leggauss(4)
        at = [(x1, p1)] if point else [(x1 + (x2 - x1) * 0.5 * (1 + u), 0.5 * v * (x2 - x1) * L * (
            p1 + (p2 - p1) * 0.5 * (1 + u)) * shorter) for u, v in zip(g.tolist(), w.tolist(), strict=True)]
        F = np.zeros((2, 6))
        for t, v in at:
            q = v * d
            lin, bend = np.array([1 - t, t]), np.array([1 - 3 * t ** 2 + 2 * t ** 3, 3 * t ** 2 - 2 * t ** 3])
            arm = np.array([t - 2 * t ** 2 + t ** 3, t ** 3 - t ** 2]) * L                          # θ → deflection
            slope, turn = np.array([-6 * t + 6 * t ** 2, 6 * t - 6 * t ** 2]) / L, np.array([1 - 4 * t + 3 * t ** 2,
                                                                                            3 * t ** 2 - 2 * t])
            along, across = (q @ x) * x, q - (q @ x) * x
            for i in range(2):
                if word[0] == "F":
                    F[i, :3] += lin[i] * along + bend[i] * across
                    F[i, 3:] += arm[i] * np.cross(x, across)
                else:
                    F[i, 3:] += lin[i] * along + turn[i] * across
                    F[i, :3] += slope[i] * np.cross(across, x)
        for v, f in zip(ends, F, strict=True):
            if v in new:
                self.say("PLOAD1", "unsupported", "on a part of a bar with offsets", c.line)
                return
            push(c.whole(0), v, f)
        self.say("PLOAD1", "supported", "on a part of a bar: the forces and moments at its ends that do the same work",
                 c.line)

    def _temperatures(self) -> dict[int, LoadData]:
        base = {c.whole(k): c.get(k + 1) for c in self.of("TEMPD") for k in range(0, len(c.fields), 2) if c.fields[k]}
        own: dict[int, dict[int, float]] = {}
        for c in self.of("TEMP"):
            for k in (1, 3, 5):
                if len(c.fields) > k and c.fields[k]:
                    self.node(c.whole(k), c)
                    own.setdefault(c.whole(0), {})[c.whole(k)] = c.get(k + 1)
        out = {}
        for sid in sorted(set(base) | set(own)):
            T = np.array([own.get(sid, {}).get(int(i), base.get(sid, np.nan)) for i in self.ids])
            on = np.isfinite(T)
            out[sid] = LoadData("temperature", self.ids[on], values=T[on])
        return out

    # ---------------------------------------------------------------------------------------- steps
    def _steps(self) -> tuple[list[Step], list[LoadData]]:
        self.moved: dict[int, list[tuple[int, tuple[int, ...], float]]] = {}
        held, equations, loads, warm = self._held(), self._multi(), self._loads(), self._temperatures()
        sums = {c.whole(0): [(c.get(1) * c.get(k), c.whole(k + 1)) for k in range(2, len(c.fields), 2)
                             if c.fields[k]] for c in self.of("LOAD")}

        def parts(sid: int, depth: int = 0) -> list[tuple[float, int]]:
            """The sets of loads behind a number with their factors; sums may contain sums."""
            if sid not in sums or depth > 8:
                return [(1.0, sid)]
            return [(f * g, w) for f, v in sums[sid] for g, w in (parts(v, depth + 1) if v != sid else [(1.0, v)])]
        modes = {}
        for c in self.of("EIGRL"):
            low, high = c.get(1, 0.0), c.get(2, 0.0)
            modes[c.whole(0)] = (low, high, c.whole(3, 0))
        for c in self.of("EIGR", "EIGB"):
            modes[c.whole(0)] = (c.get(2, 0.0), c.get(3, 0.0), c.whole(5, 0) or c.whole(4, 0))
        fixed = [Held(np.repeat(n, len(k)), np.array(k), np.zeros(len(k))) for n, k in self.locked if k]
        fixed = _joined(fixed)

        def number(case: Mapping[str, str], *words: str) -> int:
            for w in words:
                if case.get(w, "").strip().isdigit():
                    return int(case[w])
                if case.get(w):
                    self.say(f"{w} =", "unsupported", f"the value {case[w]!r}")
            return 0

        def acting(sid: int) -> list[LoadData]:
            if not sid:
                return []
            out = []
            for f, s in parts(sid):
                if s not in loads and s not in self.moved:
                    self.say("LOAD =", "unsupported", f"a set of loads that is not there or not read: {s}")
                out += [replace(w, values=np.concatenate([[f * w.values[0, 0]], w.values[0, 1:]])[None]
                                if w.kind == "spin" else f * w.values) for w in loads.get(s, [])]
            return _merged(out)
        steps: list[Step] = []
        used: list[int] = []
        kind = {101: "static", 103: "modes", 105: "buckling"}.get(self.sol, "other")
        by_number: dict[int, Step] = {}
        for i, case in self.case:
            sid = number(case, "SPC")
            if sid and sid not in held:
                self.say("SPC =", "unsupported", f"a set of conditions that is not there: {sid}")
            step = Step(case.get("SUBTITLE") or case.get("LABEL") or f"subcase {i}", kind, [*fixed, *held.get(sid, [])],
                        acting(number(case, "LOAD")))
            for f, s in parts(number(case, "LOAD")):
                for node, comp, v in self.moved.get(s, []):
                    step.held.append(Held(np.full(len(comp), node), np.array(comp), np.full(len(comp), f * v)))
            t = number(case, "TEMPERATURE(LOAD)", "TEMPERATURE(BOTH)")
            if t and t in warm:
                step.loads.append(warm[t])
            used.append(number(case, "MPC"))
            how = number(case, "METHOD")
            if how:
                if how not in modes:
                    self.say("METHOD =", "unsupported", f"a set that is not there or not read: {how}")
                low, high, count = modes.get(how, (0.0, 0.0, 1))
                if not count:
                    count = 20
                    self.say("EIGRL", "approximate", "without a number of modes: the first 20 below the upper limit")
                step.count = count
                if kind == "modes":
                    step.lowest, step.highest = max(low, 0.0), max(high, 0.0)
            stat = number(case, "STATSUB")
            if kind == "buckling":
                if not how:
                    step.kind = "static"
                else:
                    before = by_number.get(stat) or (steps[0] if steps else step)
                    if before is step:
                        self.say("METHOD =", "approximate",
                                 "without a static subcase before it: buckling under its own "
                                 "loads")
                    step.held, step.loads = list(before.held), list(before.loads)
            elif kind == "modes" and not how:
                step.kind = "static"
            elif kind == "modes":
                step.loads = []
                if stat and stat in by_number:
                    step.after = by_number[stat].name
            while step.name in [s.name for s in steps]:
                step.name += "'"
            by_number[i] = step
            steps.append(step)
        if len(set(used)) > 1:
            self.say("MPC =", "unsupported", "subcases with different equations; those of the first one are taken")
        for sid in dict.fromkeys(used[:1] if used else ([next(iter(equations))] if len(equations) == 1 else [])):
            self.equations += equations.get(sid, [])
        return steps, self._start_temperature(warm)

    def _start_temperature(self, warm: dict[int, LoadData]) -> list[LoadData]:
        """The temperature without strain: that of the case control, or the one of the materials."""
        if not warm:
            return []
        for _, case in self.case:
            for w in ("TEMPERATURE(INITIAL)", "TEMPERATURE(INIT)", "TEMPERATURE(BOTH)"):
                if case.get(w, "").isdigit() and int(case[w]) in warm:
                    return [warm[int(case[w])]] if w != "TEMPERATURE(BOTH)" else self._references()
        return self._references()

    def _references(self) -> list[LoadData]:
        T = np.zeros(len(self.ids))
        seen = np.zeros(len(self.ids), bool)
        for s, ids in self.sections.values():
            for name in [y.material for y in s.layers] or ([s.material] if s.material else []):
                r = self.material[name].reference
                rows = np.array([self.row[v] for e in ids for v in self.cell[e][1] if v in self.row], np.int64)
                if (seen[rows] & (T[rows] != r)).any():
                    self.say("TREF", "unsupported", "materials with different temperatures of reference that touch")
                T[rows], seen[rows] = r, True
        return [LoadData("temperature", self.ids, values=T)] if T.any() else []

    def _together(self, steps: list[Step], warmth: list[LoadData]) -> EngineeringModel:
        ids = np.concatenate([self.ids, [k for k, _ in self.new_nodes]]) if self.new_nodes else self.ids
        X = np.concatenate([self.X, [x for _, x in self.new_nodes]]) if self.new_nodes else self.X
        node_axes: dict[str, np.ndarray] = {}
        for s in np.unique(self.move[self.move > 0]).tolist():
            on = self.move == s
            kind, o, R = self.system[s]
            if kind != "spherical":
                self.axes[f"CORD {s}"] = Axes(kind, o, R[0], R[2])
                node_axes[f"CORD {s}"] = self.ids[on]
                continue
            for k, x in zip(self.ids[on].tolist(), self.X[on], strict=True):
                D = self.directions(s, x)
                self.axes[f"CORD {s} at {k}"] = Axes("rectangular", x, D[0], D[2])
                node_axes[f"CORD {s} at {k}"] = np.array([k])
        blocks = [CellBlock(kind, np.array([e for e, _ in v]), np.array([n for _, n in v]), asked)
                  for (kind, asked), v in self.blocks.items()]
        sections = [replace(s, elements=name) for name, (s, _) in self.sections.items()]
        used = {n for s in sections for n in ([y.material for y in s.layers] or [s.material]) if n}
        if any(s.kind == "modes" for s in steps) and "COUPMASS" not in self.param:
            self.say("mass of elements", "approximate", "lumped at the nodes there unless PARAM, COUPMASS is given; "
                     "consistent here, or lumped with solve_step(like=\"nastran\")")
        if any(s.kind == "modes" for s in steps) and any(asked == "CBAR" for _, asked in self.blocks):
            self.say("CBAR", "approximate", "Nastran leaves out its inertia about its own axis, which turns with a "
                     "twist; here it counts, unless solve_step(like=\"nastran\")")
        if not self.units.known:
            self.say("units", "decision", "the file does not say them; pass units=Units('mm', 'N', 't', 's', 'K') or "
                     "others")
        return EngineeringModel(
            Nodes(ids, X), blocks, self.title, {"file": self.path.name, "program": "nastran", "sha256": file_digest(
                self.path)}, units=self.units,
            element_sets={n: np.array(v) for n, (_, v) in self.sections.items()}, axes=self.axes, node_axes=node_axes,
            materials={n: m for n, m in self.material.items() if n in used or not n.count(" with ")},
            sections=sections, equations=self.equations, rigid=self.rigid, warmth=warmth, steps=steps)


def _joined(held: Sequence[Held]) -> list[Held]:
    """One list of conditions instead of many."""
    if not held:
        return []
    n, c, v = (np.concatenate([getattr(h, f) for h in held]) for f in ("nodes", "components", "values"))
    return [Held(n, c, v)]


def _merged(loads: Sequence[LoadData]) -> list[LoadData]:
    """Pressures, tractions and forces of one kind in one list each."""
    out: list[LoadData] = []
    for kind in ("force", "pressure", "traction"):
        same = [w for w in loads if w.kind == kind]
        if same:
            n, e, s, v = (np.concatenate([getattr(w, f) for w in same]) for f in ("nodes", "elements", "sides",
                                                                                  "values"))
            out.append(LoadData(kind, n, e, s, v))
    return out + [w for w in loads if w.kind not in ("force", "pressure", "traction")]


CARDS: dict[str, str] = {
    **dict.fromkeys(("GRID", "GRDSET"), "nodes"),
    **dict.fromkeys(("CORD1R", "CORD1C", "CORD1S", "CORD2R", "CORD2C", "CORD2S"), "coordinate systems"),
    **dict.fromkeys((*NASTRAN_CELLS, "CROD", "CTUBE", "CONROD", "CBAR", "CBEAM", "CELAS1", "CELAS2", "CBUSH", "CONM2"),
                    "elements"),
    **dict.fromkeys(("PSOLID", "PSHELL", "PCOMP", "PCOMPG", "PROD", "PTUBE", "PBAR", "PBARL", "PBEAM", "PBEAML",
                     "PELAS", "PBUSH", "BAROR", "BEAMOR"), "properties"),
    **dict.fromkeys(ELASTIC_CARDS, "materials"), **dict.fromkeys(("RBE2", "RBE3", "RBAR", "MPC", "MPCADD"),
                                                                 "constraints"),
    **dict.fromkeys(("SPC", "SPC1", "SPCADD", "SPCD"), "supports"),
    **dict.fromkeys(("FORCE", "FORCE1", "FORCE2", "MOMENT", "MOMENT1", "MOMENT2", "PLOAD1", "PLOAD2", "PLOAD4", "GRAV",
                     "RFORCE", "LOAD", "TEMP", "TEMPD"), "loads"),
    **dict.fromkeys(("EIGRL", "EIGR", "EIGB", "PARAM"), "solutions")}
"""Cards that are taken in, and what they are; the others are in the report as unsupported or unknown."""


def read_bdf(path: str | Path, units: Units | None = None) -> tuple[EngineeringModel, Compatibility]:
    """The model of a file with bulk data, with or without executive and case control, and the report about it."""
    r = _Reader(Path(path), units)
    m = r.run()
    return m, r.said
