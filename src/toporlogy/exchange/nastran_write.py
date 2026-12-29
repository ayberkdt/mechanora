"""Models as bulk data of Nastran (:mod:`toporlogy.exchange.nastran` reads it).

    said = write_bdf("bracket.bdf", m)         # fields of 16 characters; fields="small" or "free" for the others

What the file cannot say is in the report as unsupported: ties, contact, parts in a plane, equations with a right-hand
side, tables. Sections of beams are written by their numbers, the names of sets are lost, and shells and bricks are
those of Nastran.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.exchange.bulk_data import NASTRAN_CELLS, RIGID_IN_SHEAR, nastran_order, real_text
from toporlogy.exchange.compatibility import Compatibility
from toporlogy.exchange.model import EngineeringModel, PlyData, LoadData, SectionData, Step
from toporlogy.fem.frame import Section
from toporlogy.fem.mesh.cells import cell_kind, faces

__all__ = ["write_bdf"]

_WAYS = {"small": (8, 8), "large": (4, 16), "free": (4, 16)}


class _Writer:
    def __init__(self, m: EngineeringModel, fields: str) -> None:
        if fields not in _WAYS:
            raise ValueError(f"fields: {' | '.join(_WAYS)}, got {fields!r}")
        self.m, self.fields = m, fields
        self.bulk: list[str] = []
        self.said = Compatibility(m.source.get("file", ""), "written as Nastran bulk data")
        self.kind = {int(e): (b.kind, n) for b in m.blocks for e, n in zip(b.ids.tolist(), b.nodes.tolist(),
                                                                           strict=True)}
        self.section_of = {int(e): s for s in m.sections for e in m.elements_of(s.elements).tolist()}
        self.next_element = 1 + max(self.kind, default=0)
        self.next_node = 1 + int(m.nodes.ids.max(initial=0))
        self.system = {n: i for i, n in enumerate(m.axes, 1)}
        self.turn = {int(k): n for n, v in m.node_axes.items() for k in v.tolist()}
        self.place = {int(k): x for k, x in zip(m.nodes.ids.tolist(), m.nodes.points, strict=True)}
        self.points: dict[int, str] = {}

    def card(self, name: str, *values: Any) -> None:
        """One card; None is an empty field."""
        n, width = _WAYS[self.fields]
        texts = []
        for v in values:
            if v is None:
                texts.append("")
            elif isinstance(v, str):
                texts.append(v)
            elif isinstance(v, int | np.integer):
                texts.append(str(int(v)))
            else:
                texts.append(real_text(v, width))
        while texts and not texts[-1]:
            texts.pop()
        wide = width == 16
        for i in range(0, max(len(texts), 1), n):
            row = texts[i:i + n]
            head = name + "*" * wide if i == 0 else "*" if wide else "+"             # an empty line would be no line
            if self.fields == "free":
                self.bulk.append(",".join([head, *row]) + "," * (not any(row)))
            else:
                self.bulk.append((f"{head:<8}" + "".join(f"{t:>{width}}" for t in row)).rstrip())
        if wide and self.fields != "free" and len(range(0, max(len(texts), 1), n)) % 2:
            self.bulk.append("*")                                          # a large card has an even number of lines

    def lost(self, word: str, why: str, times: int = 1) -> None:
        self.said.add(word, "unsupported", why, None, times)

    def another_element(self) -> int:
        k = self.next_element
        self.next_element += 1
        return k

    def another_node(self, x: np.ndarray, why: str) -> int:
        k = self.next_node
        self.next_node += 1
        self.place[k], self.points[k] = np.asarray(x, float), why
        return k

    # ---------------------------------------------------------------------------------------- the model
    def axes(self) -> None:
        for name, a in self.m.axes.items():
            o, x, z = a.origin, a.x, a.z
            if a.angle:
                if a.kind != "rectangular":
                    self.lost("coordinate system", f"{name}: turned further, and cylindrical")
                    continue
                R = a.at(o)[0]
                x, z = R[0], R[2]
            size = max(1.0, float(np.abs(o).max()))
            self.card("CORD2C" if a.kind == "cylindrical" else "CORD2R", self.system[name], None, *o, *(o + size * z),
                      *(o + size * x))

    def nodes(self) -> None:
        for k, x in self.place.items():
            if k in self.points:
                self.bulk.append(f"$ {self.points[k]}")
            t = self.turn.get(k)
            self.card("GRID", k, None, *x, self.system[t] if t else None)
        lone = [n for n, v in self.m.node_sets.items() if len(v)]
        if lone:
            self.said.add("sets of nodes", "approximate", "bulk data has no names for them; they are left out", None,
                          len(lone))

    def start(self) -> float | None:
        """The even temperature at the beginning, or None: every node has its own."""
        if not self.m.warmth:
            return 0.0
        T = np.zeros(len(self.m.nodes.ids))
        for w in self.m.warmth:
            T[self.m.rows(w.nodes)] = w.values
        return float(T[0]) if np.ptp(T) <= 1e-12 * max(float(np.abs(T).max()), 1e-300) else None

    def materials(self) -> None:
        T = self.start()
        flat = {n for s in self.m.sections if s.kind != "solid" for n in ([y.material for y in s.layers] or
                                                                         [s.material])}
        deep = {s.material for s in self.m.sections if s.kind == "solid"}
        self.law: dict[tuple[str, bool], int] = {}
        for name, q in self.m.materials.items():
            for word in q.beyond:
                self.lost(f"{name}: {word}", "a law that is not elastic")
            if q.tables:
                self.lost(f"{name}: values over temperature", "the first ones are written")
            for solid in (True, False):
                if name not in (deep if solid else flat) or not solid and q.kind == "isotropic" and (name, True) in \
                        self.law:
                    if q.kind == "isotropic" and (name, True) in self.law:
                        self.law[name, False] = self.law[name, True]
                    continue
                k = self.law[name, solid] = 1 + len(set(self.law.values()))
                a, v = q.expansion if len(q.expansion) else np.zeros(3), q.values
                self.bulk.append(f"$ material {name}")
                warm = T if T else None
                if q.kind == "isotropic":
                    if np.ptp(a) > 0.0:
                        self.lost(f"{name}: expansion", "one for each direction in an isotropic material")
                    self.card("MAT1", k, v["E"], None, v["nu"], q.density or None, float(a[0]) or None, warm)
                elif solid and q.kind in ("orthotropic", "anisotropic"):
                    i = [0, 1, 2, 5, 3, 4]                                      # there xx yy zz xy yz zx
                    D = q.stiffness()[np.ix_(i, i)]
                    self.card("MAT9", k, *(float(x) for x in D[np.triu_indices(6)]), q.density or None,
                              *(float(x) or None for x in a), None, None, None, warm)
                elif not solid and q.kind in ("orthotropic", "lamina"):
                    self.card("MAT8", k, v["E1"], v["E2"], v["nu12"], v["G12"], v["G13"], v["G23"], q.density or None,
                              float(a[0]) or None, float(a[1]) or None, warm)
                else:
                    self.lost(name, f"a {q.kind} material of a {'solid' if solid else 'shell or beam'}")

    def elements(self) -> None:
        for i, s in enumerate(self.m.sections, 1):
            ids = self.m.elements_of(s.elements).tolist()
            if not ids:
                continue
            self.bulk.append(f"$ section {s.elements}")
            if s.kind == "solid":
                self.solids(i, s, ids)
            elif s.kind in ("shell", "membrane"):
                self.shells(i, s, ids)
            elif s.kind in ("beam", "bar"):
                self.members(i, s, ids)
            elif s.kind == "spring":
                self.springs(i, s, ids)
            elif s.kind == "mass":
                v = s.values
                for e in ids:
                    self.card("CONM2", e, self.kind[e][1][0], None, v["m"], None, None, None, None, v.get("Ixx"),
                              -v["Ixy"] if v.get("Ixy") else None, v.get("Iyy"), -v["Ixz"] if v.get("Ixz") else None,
                              -v["Iyz"] if v.get("Iyz") else None, v.get("Izz"))
            elif s.kind != "none":
                self.lost(s.kind, f"parts in a plane are not written ({s.elements})", len(ids))

    def solids(self, i: int, s: SectionData, ids: list[int]) -> None:
        if (s.material, True) not in self.law:
            return
        turned = s.axes and self.m.materials[s.material].kind != "isotropic"
        self.card("PSOLID", i, self.law[s.material, True], self.system[s.axes] if turned else None)
        for e in ids:
            kind, nodes = self.kind[e]
            name = next((n for n, t in NASTRAN_CELLS.items() if kind in t.values()), "")
            if not name:
                self.lost(f"solid of {kind}", "no such element")
                continue
            c = [0] * len(nodes)
            for own, there in enumerate(nastran_order(kind).tolist()):
                c[there] = nodes[own]
            self.card(name, e, i, *c)

    def shells(self, i: int, s: SectionData, ids: list[int]) -> None:
        plies = s.layers or [PlyData(s.material, s.thickness, 0.0)]
        if any((y.material, False) not in self.law for y in plies):
            return
        even = not s.layers and self.m.materials[s.material].kind == "isotropic"
        system = None
        if even:
            q = self.law[s.material, False]
            self.card("PSHELL", i, q, s.thickness, *((q, None, q) if s.kind == "shell" else ()))
        elif s.kind == "membrane":
            self.lost("membrane", "of plies")
            return
        else:
            total = sum(y.thickness for y in plies)
            self.card("PCOMP", i, s.offset - 0.5 * total, None, None, None, None, None, None,
                      *(x for y in plies for x in (self.law[y.material, False], y.thickness, y.angle, "YES")))
            system = self.system[s.axes] if s.axes else 0
        for e in ids:
            kind, nodes = self.kind[e]
            name = {"T3": "CTRIA3", "Q4": "CQUAD4", "T6": "CTRIA6", "Q8": "CQUAD8"}.get(kind)
            if name is None:
                self.lost(f"shell of {kind}", "no such element")
                continue
            way, off = system, (s.offset or None) if even else None
            if system == 0 and abs(self.normal(nodes, kind)[0]) > math.cos(math.radians(0.1)):
                way = self.upright()                                     # direction 1 is the global z where x is normal
            self.card(name, e, i, *nodes, *([None] * 4 if kind == "Q8" else []), way, off)

    def normal(self, nodes: list[int], kind: str) -> np.ndarray:
        P = np.array([self.place[v] for v in nodes[:3]])
        n = np.cross(P[1] - P[0], P[2] - P[0])
        return np.asarray(n / np.linalg.norm(n))

    def upright(self) -> int:
        if "" not in self.system:
            self.system[""] = 1 + max(self.system.values(), default=0)
            self.bulk.append("$ x along the global z")
            self.card("CORD2R", self.system[""], None, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
        return self.system[""]

    def members(self, i: int, s: SectionData, ids: list[int]) -> None:
        if (s.material, False) not in self.law:
            return
        law, v = self.law[s.material, False], s.values
        beside = any(v.get(k) for k in ("cy", "cz", "sy", "sz"))
        if s.kind == "bar":
            self.card("PROD", i, law, v["A"])
        else:
            if s.shape:
                b = {"rectangle": lambda: Section.rectangle(v["b"], v["h"]), "rod": lambda: Section.tube(v["d"]),
                     "tube": lambda: Section.tube(v["d"], v["t"]), "box": lambda: Section.box(v["b"], v["h"], v["t"])}[
                         s.shape]()
                v = {"A": b.A, "Iy": b.Iy, "Iz": b.Iz, "J": b.J, "ky": b.ky, "kz": b.kz}
                self.said.add(f"beam of the shape {s.shape}", "supported", "written by its numbers")
            k = [None if v.get(n, 5.0 / 6.0) >= 0.99 * RIGID_IN_SHEAR else v.get(n) or 5.0 / 6.0 for n in ("ky", "kz")]
            if beside:
                if v.get("sy") or v.get("sz") or "sy" not in v:
                    self.lost("beam", "its centre of shear is beside the line of the nodes")
                c = [v.get("cy", 0.0), v.get("cz", 0.0)]
                self.card("PBEAM", i, law, v["A"], v["Iz"], v["Iy"], v.get("Iyz"), v["J"], None, *[None] * 8,
                          *(0.0 if q is None else q for q in k), *[None] * 6, *c, *c, *c, *c)
            else:
                self.card("PBAR", i, law, v["A"], v["Iz"], v["Iy"], v["J"], None, None, *[None] * 8, *k,
                          v.get("Iyz") or None)
        for e in ids:
            kind, nodes = self.kind[e]
            pairs = [nodes] if kind == "L2" else [[nodes[0], nodes[2]], [nodes[2], nodes[1]]]
            if len(pairs) > 1:
                self.said.add("beam with three nodes", "approximate", "two beams with two nodes")
            for j, p in enumerate(pairs):
                n = e if j == 0 else self.another_element()
                self.part_of = getattr(self, "part_of", {})
                self.part_of.setdefault(e, []).append(n)
                if s.kind == "bar":
                    self.card("CROD", n, i, *p)
                    continue
                self.card("CBEAM" if beside else "CBAR", n, i, *p, *self.in_axes(p[0], self.y_of(s, p)))

    def y_of(self, s: SectionData, p: list[int]) -> np.ndarray:
        if len(s.up):
            return s.up
        d = self.place[p[1]] - self.place[p[0]]
        return np.asarray(np.cross([0.0, 0.0, 1.0], d) if np.hypot(d[0], d[1]) > 1e-9 * np.linalg.norm(d)
                          else [0.0, 1.0, 0.0])

    def in_axes(self, node: int, v: np.ndarray) -> list[float]:
        t = self.turn.get(node)
        return [float(x) for x in (v if t is None else self.m.axes[t].at(self.place[node])[0] @ v)]

    def springs(self, i: int, s: SectionData, ids: list[int]) -> None:
        v = s.values
        for e in ids:
            nodes = self.kind[e][1]
            each = {int(v["component"]): (v["k"], int(v.get("other", v["component"])))} if "component" in v else {
                c: (v[f"k{c}"], c) for c in range(6) if v.get(f"k{c}")}
            d = self.place[nodes[1]] - self.place[nodes[0]] if len(nodes) == 2 else np.zeros(3)
            size = float(np.linalg.norm(d))
            if each and not s.axes:
                for j, (c, (k, other)) in enumerate(each.items()):
                    self.card("CELAS2", e if j == 0 else self.another_element(), k, nodes[0], c + 1,
                              *((nodes[1], other + 1) if len(nodes) == 2 else ()))
                continue
            if s.axes and size > 0.0:
                x = self.m.axes[s.axes].at(self.place[nodes[0]])[0]
                if np.linalg.norm(np.cross(x[0], d)) > 1e-9 * size or set(each) - {0, 3} or "component" in v:
                    self.lost("spring", "between two places, in directions of its own that are not along it")
                    continue
            K = [each[c][0] if c in each else None for c in range(6)] if each else [v["k"]]
            self.card("PBUSH", 100000 + e, "K", *K)
            if size > 0.0:
                up = np.eye(3)[int(np.argmin(np.abs(d)))]
                self.card("CBUSH", e, 100000 + e, *nodes, *self.in_axes(nodes[0], up))
            else:
                self.card("CBUSH", e, 100000 + e, nodes[0], nodes[1] if len(nodes) == 2 else None, None, None, None,
                          self.system[s.axes] if s.axes else 0)

    def constraints(self) -> None:
        for e in self.m.equations:
            if e.value:
                self.lost("equation", "with a right-hand side")
                continue
            row: list[Any] = [1]
            for j, (n, c, f) in enumerate(zip(e.nodes.tolist(), e.components.tolist(), e.factors.tolist(),
                                              strict=True)):
                row += [n, c + 1, f] + ([None, None] if j % 2 else [])
            self.card("MPC", *row)
        for r in self.m.rigid:
            comp = "".join(str(c + 1) for c in sorted(r.components))
            if r.turning:
                self.lost("rigid body", "with its rotations at a node of their own")
                continue
            number = self.another_element()
            if r.kind == "rigid":
                self.card("RBE2", number, r.lead, comp, *r.nodes.tolist())
            else:
                w = r.weights if len(r.weights) else np.ones(len(r.nodes))
                same = {x: r.nodes[w == x].tolist() for x in dict.fromkeys(w.tolist())}
                self.card("RBE3", number, None, r.lead, comp, *(q for x, n in same.items() for q in (x, "123", *n)))
        for word, many in (("tie", self.m.ties), ("contact", self.m.contacts)):
            if many:
                self.lost(word, "faces that are glued or may touch are not written", len(many))

    # ---------------------------------------------------------------------------------------- steps
    def factor(self, s: Step, history: str) -> float:
        if not history:
            return 1.0
        h = np.array(self.m.histories[history])
        return float(np.interp(s.time, h[:, 0], h[:, 1]))

    def steps(self) -> list[str]:
        """The cards of all steps; returns executive and case control."""
        kinds = {s.kind for s in self.m.steps}
        sol = 105 if "buckling" in kinds else 103 if "modes" in kinds else 101
        out = [f"SOL {sol}", "CEND", f"TITLE = {self.m.name}" if self.m.name else "", "ECHO = NONE"]
        if self.m.equations:
            out.append("MPC = 1")
        if self.start() is None:
            for w in self.m.warmth:
                self.temperatures(900, w.nodes, w.values)
            out.append("TEMPERATURE(INITIAL) = 900")
        number: dict[str, int] = {}
        n = 0
        for i, s in enumerate(self.m.steps, 1):
            if s.kind not in ("static", "modes", "buckling") or s.kind == "buckling" and sol != 105 or \
                    s.kind == "modes" and sol != 103:
                self.lost(f"step {s.name or i}", f"{s.kind} beside a solution {sol}, or not known to it")
                continue
            if s.large:
                self.lost(f"step {s.name or i}", "large displacements")
            self.held(i, s)
            loads = self.loads(i, s)
            warm = any(w.kind == "temperature" for w in s.loads)
            act = [f"  SPC = {i}"] * bool(s.held) + [f"  LOAD = {i}"] * loads + [f"  TEMPERATURE(LOAD) = {i}"] * warm
            n += 1
            if s.kind == "static":
                number[s.name] = n
                out += [f"SUBCASE {n}", f"  SUBTITLE = {s.name or f'step {i}'}", *act, "  DISPLACEMENT = ALL",
                        "  SPCFORCES = ALL"]
                continue
            if s.kind == "buckling":
                out += [f"SUBCASE {n}", f"  SUBTITLE = {s.name or f'step {i}'}: loads", *act, "  DISPLACEMENT = ALL"]
                before, n = n, n + 1
            else:
                before = number.get(s.after, 0)
            self.card("EIGRL", i, s.lowest or None, s.highest or None, s.count)
            out += [f"SUBCASE {n}", f"  SUBTITLE = {s.name or f'step {i}'}", *[f"  SPC = {i}"] * bool(s.held),
                    f"  METHOD = {i}", *[f"  STATSUB = {before}"] * bool(before), "  DISPLACEMENT = ALL"]
        return [r for r in out if r]

    def held(self, i: int, s: Step) -> None:
        fixed: dict[int, set[int]] = {}
        moved: dict[tuple[int, int], float] = {}
        for h in s.held:
            f = self.factor(s, h.history)
            for n, c, v in zip(h.nodes.tolist(), h.components.tolist(), h.values.tolist(), strict=True):
                moved[n, c] = f * v
        for (n, c), v in moved.items():
            if v == 0.0:
                fixed.setdefault(n, set()).add(c + 1)
            else:
                self.card("SPC", i, n, c + 1, v)
        same: dict[str, list[int]] = {}
        for n, cs in fixed.items():
            same.setdefault("".join(map(str, sorted(cs))), []).append(n)
        for comp, ns in same.items():
            self.card("SPC1", i, comp, *ns)
        for n in self.points:
            self.card("SPC1", i, "123456", n)

    def temperatures(self, sid: int, nodes: np.ndarray, values: np.ndarray) -> None:
        for k in range(0, len(nodes), 3):
            self.card("TEMP", sid, *(x for n, v in zip(nodes[k:k + 3].tolist(), values[k:k + 3].tolist(), strict=True)
                                     for x in (n, v)))

    def loads(self, i: int, s: Step) -> bool:
        first = len(self.bulk)
        extra: dict[int, np.ndarray] = {}
        for w in s.loads:
            f = self.factor(s, w.history)
            if w.kind == "force":
                for n, v in zip(w.nodes.tolist(), f * w.values, strict=True):
                    t = self.turn.get(n)
                    for name, x in (("FORCE", v[:3]), ("MOMENT", v[3:])):
                        if x.any():
                            self.card(name, i, n, self.system[t] if t else 0, 1.0, *x)
            elif w.kind == "temperature":
                n = len(self.bulk)
                self.temperatures(i, w.nodes, f * w.values)
                first += len(self.bulk) - n
            elif w.kind == "gravity":
                if len(w.elements) and set(self.kind) - set(w.elements.tolist()):
                    self.lost("gravity", "on some of the elements")
                self.card("GRAV", i, 0, 1.0, *(f * w.values[0]))
            elif w.kind == "spin":
                v = w.values[0]
                if len(w.elements) and set(self.kind) - set(w.elements.tolist()):
                    self.lost("rotation", "of some of the elements")
                if f * v[0] < 0.0:
                    self.lost("rotation", "with a negative factor")
                    continue
                g = self.another_node(v[1:4], "a point of the axis of rotation") if v[1:4].any() else 0
                if g:
                    self.card("SPC1", i, "123456", g)
                self.card("RFORCE", i, g, 0, math.sqrt(f * v[0]) / (2.0 * math.pi), *(v[4:7] / np.linalg.norm(v[4:7])))
            else:
                self.surface(i, w, f, extra)
        for n, v in extra.items():
            self.card("FORCE", i, n, 0, 1.0, *v)
        return len(self.bulk) > first

    def surface(self, i: int, w: LoadData, f: float, extra: dict[int, np.ndarray]) -> None:
        for e, side, v in zip(w.elements.tolist(), w.sides.tolist(), f * w.values, strict=True):
            kind, nodes = self.kind[e]
            role = self.section_of[e].kind
            size = float(np.linalg.norm(v))
            way: list[Any] = [None, *(v / size)] if w.kind == "traction" and size > 0.0 else []
            if role == "solid":
                local = list(faces(kind)[side][1])
                n = cell_kind(kind).n_vertices
                at = [nodes[k] for k in local if k < n]
                other = at[2] if len(at) == 4 else next(q for q in nodes[:n] if q not in at) if n == 4 else None
                self.card("PLOAD4", i, e, size if way else float(v), None, None, None, at[0], other, *way)
            elif role in ("shell", "membrane") and side < 2:
                p = size if way else float(v) * (1.0 if side == 1 else -1.0)
                self.card("PLOAD4", i, e, p, None, None, None, None, None, *way)
            elif role in ("shell", "membrane") and w.kind == "traction":
                n, j = cell_kind(kind).n_vertices, side - 2
                line = [nodes[j], *([nodes[n + j]] if len(nodes) > n else []), nodes[(j + 1) % n]]
                for a, b in zip(line, line[1:], strict=False):
                    h = 0.5 * float(np.linalg.norm(self.place[a] - self.place[b])) * v
                    for k in (a, b):
                        extra[k] = extra.get(k, np.zeros(3)) + h
                self.said.add("traction along an edge", "approximate", "forces at the nodes of the edge")
            elif role == "beam" and w.kind == "traction":
                for k in self.part_of[e]:
                    for name, p in zip(("FX", "FY", "FZ"), v.tolist(), strict=True):
                        if p:
                            self.card("PLOAD1", i, k, name, "FR", 0.0, p, 1.0, p)
            else:
                self.lost(w.kind, f"on a {role}")

    def text(self) -> str:
        self.axes()
        self.materials()
        self.elements()
        self.constraints()
        control = self.steps()
        body, self.bulk = self.bulk, []
        self.nodes()
        params = ["PARAM,POST,-1", "PARAM,AUTOSPC,YES", "PARAM,COUPMASS,1"]
        return "\n".join(["$ written by toporlogy; the units are those of the model", *control, "BEGIN BULK", *params,
                          *self.bulk, *body, "ENDDATA", ""])


def write_bdf(path: str | Path, m: EngineeringModel, fields: str = "large") -> Compatibility:
    """The model as a file for Nastran, and what of it the file does not say. ``fields``: large (16 characters), small
    (8, numbers of 5 to 7 digits) or free (between commas, up to 16)."""
    m.require()
    w = _Writer(m, fields)
    text = w.text()
    Path(path).write_text(text, encoding="ascii", errors="replace")
    return w.said
