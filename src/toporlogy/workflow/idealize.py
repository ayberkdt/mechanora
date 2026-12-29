"""Beam, shell or solid: the simplest model that is good enough.

    q = Question(held=("root",), loads={"tip": [("tip", (0, 0, -100.0))]}, modes=2)
    a = answer_by("beam", part, steel, q)
    a.values["tip"], a.doubt["tip"]                     # the work of the load; how far off it may be, as a share
    c = simplest(part, steel, q, tolerance=0.02)        # tries beam, shell, solid in this order
    c.kind, c.tried

**What is asked** are the work of the loads (their deflection in the mean, times the force) and natural frequencies.

**The doubt** of an answer is computed from the simple model alone. Each reason why it can be wrong has a number: the
share of the strain energy that sits where the model is known to fail, times how badly the model fits there. For a beam
these are its held ends, where a section can neither become narrower nor warp (over about its own size, and over
√(E C_w/G J) for the torque in an open one); the shear; thin walls that bend by themselves, when a load acts on them or
when their own frequency is near; a curved axis. For a shell: the zones of the joints, where walls run into each other;
bending of walls that are not much wider than thick; the shear across the wall; walls on a small radius; what is in no
wall at all. "always" is 1: what is left when none of the others is there.

The numbers are added with weights to d, the share of the flexibility that may be wrong: the work of a load lies within
1 ± d times the answer, a frequency between f/√(1 + d) and f/√(1 − d). The third frequency of the part is the third
smallest, not the third of the model, so its range goes from the third smallest of all lower ends to the third smallest
of all upper ends, with some modes more than were asked for. ``doubt`` is the larger distance of the ends from the
answer, as a share of it.

The weights are no theory: they were fitted to :data:`CASES` solids of simple parts and tried on others that had been
held back (record GP_G6d, with the share of parts for which the doubt was too small). Outside of such parts, bars of one
section and parts of plates and tubes with one held end, the doubt is a hint. It says nothing about stresses."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.cad.cross_sections import NoAxis
from toporlogy.cad.middle import NotThin
from toporlogy.cad.model import CadPart
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import MeshingError
from toporlogy.fem.structure import static_solution
from toporlogy.workflow.meshing import mesh_part
from toporlogy.workflow.slender import BeamOfPart, beam_of
from toporlogy.workflow.thin import ShellOfPart, shell_of

__all__ = ["CASES", "Answer", "Chosen", "Question", "answer_by", "expected", "simplest"]

BEAM = ("always", "held ends", "held torsion", "shear", "walls", "curved axis")
SHELL = ("always", "joints", "narrow walls", "shear", "small radius", "no wall")
CASES = 40
WEIGHTS: dict[str, tuple[float, ...]] = {"beam": (0.01, 0.039, 1.1, 0.12, 0.35, 1.0),
                                         "shell": (0.018, 0.32, 0.01, 1.3, 0.052, 1.0)}
"""In the order of :data:`BEAM` and :data:`SHELL`. The weight of a curved axis is a guess: no part had one. That of "no
wall" is no fit: a share of the volume that the walls have too much or too little is the same share of the flexibility
of a bar that is pulled."""


@dataclass(frozen=True)
class Question:
    """``held``: faces of the part, by name or number; ``loads``: {case: [(face, force), …]}, each spread evenly over
    its face; ``modes``: how many natural frequencies."""

    held: tuple[str | int, ...]
    loads: Mapping[str, Sequence[tuple[str | int, Any]]]
    modes: int = 0


@dataclass(frozen=True, eq=False)
class Answer:
    """``values``: the work F·u of every load case and the frequencies ``f1``, ``f2``, … in Hz; ``reasons``: for each of
    them, and for the modes in ``more``, the shares of the notes of the module by name; ``within``: the range in which
    the value of the part is expected; ``doubt``: how far that range goes, as a share of the value. Both are None for a
    solid, whose error is that of its mesh."""

    kind: str
    values: dict[str, float]
    reasons: dict[str, dict[str, float]]
    unknowns: int
    model: Any = field(repr=False)
    notes: tuple[str, ...] = ()
    more: dict[str, float] = field(default_factory=dict)

    @property
    def within(self) -> dict[str, tuple[float, float]] | None:
        return None if self.kind == "solid" else expected(self.kind, {**self.values, **self.more}, self.reasons)

    @property
    def doubt(self) -> dict[str, float] | None:
        w = self.within
        return None if w is None else {g: max(w[g][1] / v - 1.0, 1.0 - w[g][0] / v) for g, v in self.values.items()}


def _is_mode(name: str) -> bool:
    return name[0] == "f" and name[1:].isdigit()


def expected(kind: str, values: Mapping[str, float], reasons: Mapping[str, Mapping[str, float]],
             weights: Sequence[float] | None = None) -> dict[str, tuple[float, float]]:
    """The ranges of :class:`Answer` for the answers of a beam or shell."""
    w = dict(zip(BEAM if kind == "beam" else SHELL, WEIGHTS[kind] if weights is None else weights, strict=True))
    d = {g: sum(w[k] * v for k, v in r.items()) for g, r in reasons.items()}
    out = {g: (v * max(0.0, 1.0 - d[g]), v * (1.0 + d[g])) for g, v in values.items() if not _is_mode(g)}
    modes = [g for g in values if _is_mode(g)]
    low = sorted(values[g] / math.sqrt(1.0 + d[g]) for g in modes)
    high = sorted(values[g] / math.sqrt(1.0 - d[g]) if d[g] < 1.0 else math.inf for g in modes)
    for k, g in enumerate(sorted(modes, key=lambda g: values[g])):
        out[g] = (low[k], high[k])
    return out


@dataclass(frozen=True, eq=False)
class Chosen:
    """``answer`` of the simplest model whose doubt is within the tolerance; ``tried``: kinds and why they were not
    taken."""

    answer: Answer
    tried: tuple[tuple[str, str], ...]

    @property
    def kind(self) -> str:
        return self.answer.kind


def _numbers(part: CadPart, face: str | int) -> list[int]:
    ids = [f.id for f in part.faces if f.name == face] if isinstance(face, str) else [int(face)]
    if not ids:
        raise ValueError(f"{part.name} has no face with the name {face!r}")
    return ids


def answer_by(kind: str, part: CadPart, material: Elastic, q: Question, size: float | None = None) -> Answer:
    """The answers of one kind of model. ``size``: of the cells of a solid or shell, the length of the members of a
    beam; by default a member is an eighth of the length, an element of a shell a sixth of the width of its walls."""
    if kind == "beam":
        return _beam(part, material, q, size)
    if kind == "shell":
        return _shell(part, material, q, size)
    if kind != "solid":
        raise ValueError(f"beam, shell or solid, got {kind!r}")
    if size is None:
        raise ValueError("a solid needs the size of its cells")
    m = ElasticModel(mesh_part(part, size).mesh, material)
    for f in q.held:
        for k in _numbers(part, f):
            m.fix(f"face {k}")
    for case, loads in q.loads.items():
        for f, F in loads:
            ids = _numbers(part, f)
            total = sum(part.faces[k].area for k in ids)
            for k in ids:
                m.force(f"face {k}", np.asarray(F, float) * part.faces[k].area / total, case=case)
    values = {}
    if q.loads:
        s = static_solution(m, "direct")
        values = {c: float(s.F[:, s.cases.index(c)] @ s.U[:, s.cases.index(c)]) for c in q.loads}
    if q.modes:
        values |= {f"f{i + 1}": float(v) for i, v in enumerate(m.modes(q.modes)[0])}
    return Answer("solid", values, {}, m.n_total, m)


# ------------------------------------------------------------------------------------------------ beams
def _beam(part: CadPart, material: Elastic, q: Question, size: float | None) -> Answer:
    held = [k for f in q.held for k in _numbers(part, f)]
    loaded = {k for v in q.loads.values() for f, _ in v for k in _numbers(part, f)}
    ends = sorted({*held, *loaded})
    b = beam_of(part, material, 8, (ends[0], ends[1]) if len(ends) == 2 else None)
    if size is not None:
        b = beam_of(part, material, max(1, round(b.axis.length / size)), b.axis.caps)
    f, node = b.frame, {b.axis.caps[0]: 0, b.axis.caps[1]: b.end}
    for k in (*held, *loaded):
        if k not in node:
            raise NoAxis(f"face {k} of {part.name} is no end of its axis")
    for k in held:
        f.fix(node[k])
    for case, loads in q.loads.items():
        for face, F in loads:
            ids = _numbers(part, face)
            for k in ids:
                f.force(node[k], np.asarray(F, float) / len(ids), case=case)
    values: dict[str, float] = {}
    if q.modes:
        hz, phi = f.modes(min(2 * q.modes + 4, f.n - 6))
        values = {f"f{i + 1}": float(v) for i, v in enumerate(hz)}
        M = f.mass()
        for i, v in enumerate(hz):                            # the forces of inertia: they bend it to the same shape
            P = (2 * math.pi * float(v)) ** 2 * np.asarray(M @ phi[..., i].ravel()).reshape(len(f.X), -1)
            for n in range(len(f.X)):
                f.force(n, P[n, :3], P[n, 3:], case=f"f{i + 1}")
    s = f.solve()
    U, F0 = s.base.U, s.base.F
    for c in q.loads:
        values[c] = float(F0[:, s.base.cases.index(c)] @ U[:, s.base.cases.index(c)])
    reasons = {c: _beam_reasons(b, s, c, [node[k] for k in held], material, values[c] if c not in q.loads else None)
               for c in values}
    asked = (*q.loads, *(f"f{i + 1}" for i in range(q.modes)))
    return Answer("beam", {k: values[k] for k in asked}, reasons, f.n, b, b.notes,
                  {k: v for k, v in values.items() if k not in asked})


def _beam_reasons(b: BeamOfPart, s: Any, case: str, held: Sequence[int], m: Elastic, hz: float | None
                  ) -> dict[str, float]:
    f, n = b.frame, len(b.frame.members)
    g, w = np.polynomial.legendre.leggauss(3)
    whole, ends, torsion, walls, curved = np.zeros(4), 0.0, 0.0, 0.0, 0.0
    bend = np.arccos(np.clip(np.einsum("ni,ni->n", b.axis.tangents[:-1], b.axis.tangents[1:]), -1.0, 1.0))
    R = float(np.diff(b.axis.way).sum() / max(float(bend.sum()), 1e-12))
    G = m.E / 2 / (1 + m.nu)
    for i in range(n):
        x = b.sections[i].section
        L = float(f.L[i])
        e = x.energies(s.forces(i, 0.5 * L * (1 + g), case), m)
        whole += 0.5 * L * (w @ e)
        d = 2.0 * math.sqrt((x.Iy + x.Iz) / x.A)
        reach = min(math.sqrt(m.E * b.sections[i].Cw / (G * x.J)) + 0.2 * d, b.axis.length)
        for at, place in ((0.0, f.members[i][0]), (L, f.members[i][1])):
            if place in held:
                q = x.energies(s.forces(i, at, case), m)[0]
                ends += d * float(q[0] + q[3])
                torsion += reach * float(q[2])
        t, wide = b.sections[i].wall
        plate = m.E * t ** 3 / 12 / (1 - m.nu ** 2)
        if hz is not None:
            own = 0.5 * math.pi * math.sqrt(plate / ((m.rho or 1.0) * t)) / wide ** 2
            walls = max(walls, (hz / own) ** 2)
        curved = max(curved, (d / R) ** 2)
    U = float(whole.sum())
    if hz is None:                                                    # a force across a wall at the end bends the wall
        x, L = b.sections[-1].section, float(f.L[-1])
        t, wide = b.sections[-1].wall
        F = s.forces(n - 1, L, case)[0]
        V = float(F[1] ** 2 + F[2] ** 2)
        walls = 0.5 * V * wide ** 3 / (3 * m.E * t ** 3 / 12 * max(wide, x.A / t)) / U
    return {"always": 1.0, "held ends": ends / U, "held torsion": torsion / U, "shear": float(whole[1]) / U,
            "walls": walls, "curved axis": curved}


# ------------------------------------------------------------------------------------------------ shells
def _shell(part: CadPart, material: Elastic, q: Question, size: float | None) -> Answer:
    from toporlogy.cad.middle import middle_of
    m = middle_of(part)
    if size is None:
        wide = m.widths
        size = max(float(min(wide)) / 6.0, math.sqrt(sum(f.area for f in m.surface.faces) / 6000.0))
    s = shell_of(part, material, size, m)
    for f in q.held:
        for k in _numbers(part, f):
            s.fix(k)
    for case, loads in q.loads.items():
        for f, F in loads:
            ids = _numbers(part, f)
            total = sum(part.faces[k].area for k in ids)
            for k in ids:
                s.push(k, np.asarray(F, float) * part.faces[k].area / total, case)
    values: dict[str, float] = {}
    shapes: dict[str, np.ndarray] = {}
    if q.loads:
        a = s.solve()
        for c in q.loads:
            i = a.cases.index(c)
            values[c], shapes[c] = float(a.F[:, i] @ a.U[:, i]), a.U[:, i]
    if q.modes:
        hz, phi = s.modes(q.modes + 3)
        for i, v in enumerate(hz):
            values[f"f{i + 1}"], shapes[f"f{i + 1}"] = float(v), phi[:, i]
    asked = (*q.loads, *(f"f{i + 1}" for i in range(q.modes)))
    return Answer("shell", {k: values[k] for k in asked}, {c: _shell_reasons(s, u) for c, u in shapes.items()},
                  6 * s.mesh.nn, s, m.notes, {k: v for k, v in values.items() if k not in asked})


def _shell_reasons(s: ShellOfPart, u: np.ndarray) -> dict[str, float]:
    h, m = s.shell, s.middle
    e = np.asarray(h.strains(u, "gauss"))                                                           # (ne, 4, 8)
    C, dA, t = h.C, h.dA, s.thickness
    stretch = 0.5 * np.einsum("eqi,eij,eqj,eq->e", e[..., :3], C[:, :3, :3], e[..., :3], dA)
    whole = 0.5 * np.einsum("eqi,eij,eqj,eq->e", e, C, e, dA)
    shear = 0.5 * np.einsum("eqi,eij,eqj,eq->e", e[..., 6:], C[:, 6:, 6:], e[..., 6:], dA)
    bend = np.maximum(whole - stretch - shear, 0.0)
    U = float(whole.sum())
    wide = np.asarray(m.widths)[s.face_of]
    curve = np.array([float(np.abs(m.bends(i)).max()) for i in range(len(m.surface.faces))])[s.face_of]
    # the energy per area next to a joint, over a strip half as wide as the other wall is thick
    joints = float(bend @ s.beside_joints)
    return {"always": 1.0, "joints": joints / U, "narrow walls": float((bend + shear) @ (t / wide)) / U,
            "shear": float(shear.sum()) / U, "small radius": float(whole @ (t * curve)) / U, "no wall": abs(m.rest)}


# ------------------------------------------------------------------------------------------------ the choice
def simplest(part: CadPart, material: Elastic, q: Question, tolerance: float, size: float,
             kinds: Sequence[str] = ("beam", "shell", "solid")) -> Chosen:
    """The first of ``kinds`` whose doubt about every answer is within ``tolerance`` (a share); a solid with cells of
    ``size`` when none is."""
    if not tolerance > 0.0:
        raise ValueError("a tolerance above 0")
    tried = []
    for kind in kinds:
        if kind == "solid":
            break
        try:
            a = answer_by(kind, part, material, q)
        except (NoAxis, NotThin, MeshingError, ValueError) as e:
            tried.append((kind, str(e)))
            continue
        assert a.doubt is not None
        worst = max(a.doubt, key=lambda g: a.doubt[g])                                              # type: ignore[index]
        if a.doubt[worst] <= tolerance:
            return Chosen(a, tuple(tried))
        why = max(a.reasons[worst], key=lambda k: a.reasons[worst][k])
        tried.append((kind, f"{worst} may be off by {a.doubt[worst]:.1%}, most of all for: {why}"))
    if "solid" not in kinds:
        raise ValueError("no kind of model is good enough: " + "; ".join(f"{k}: {w}" for k, w in tried))
    return Chosen(answer_by("solid", part, material, q, size), tuple(tried))
