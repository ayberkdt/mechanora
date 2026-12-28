"""Sizes of the sections of a frame as a design: heights, widths, diameters, walls
(``docs/foundations/prereg/FD_O02_shape_and_sizes.md``).

A :class:`SizedFrame` is a :class:`~toporlogy.fem.frame.Frame` and groups of its members; the members of a group have
one section of a family (:data:`FAMILIES`) whose sizes are numbers of the design, or given. :func:`sizing_study` makes a
:class:`~toporlogy.optimization.study.Study` of it: ``Compliance`` and ``Displacement`` work as elsewhere, and there are
:class:`FrameMass`, :class:`FrameStress` (a field, for an :class:`~toporlogy.optimization.local.Aggregated`) and
:class:`FrameFrequency`.

**Derivatives.** The section values (areas, moments of inertia, torsion constant, shear factors, corners) are written in
torch and differentiated there; they are the formulas of :class:`~toporlogy.fem.frame.Section`, and the tests hold one
against the other. The member matrices are linear in the compliance and the mass of a section but for one inverse, whose
change is known (:meth:`~toporlogy.fem.frame.Frame.change_of_members`). So the derivatives are those of the frame
theory, without differences, for loads along the members and for their own weight as well.

**Not here.** Choosing from a list of sizes: round the result and calculate it again. Buckling of the members and of the
frame; the axial forces of the result go into :meth:`~toporlogy.fem.frame.Frame.stiffness_of_tension`.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import torch

from toporlogy.design.chain import Chain, Embed
from toporlogy.fem.frame import Frame, Section
from toporlogy.optimization.laminate_design import VariableDomain, VariableRange
from toporlogy.optimization.local import LocalField
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.study import Constraint, Study

__all__ = ["FAMILIES", "Family", "FrameFrequency", "FrameMass", "FrameStress", "SizedFrame", "SizedGroup",
           "SizingPhysics", "member_matrices", "sizing_study"]

_PLANE = np.array([0, 1, 5])
_CORNERS = torch.tensor([[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]], dtype=torch.float64)


# ------------------------------------------------------------------------------------------------ sections in torch
def _torsion_of_a_rectangle(b: torch.Tensor, h: torch.Tensor) -> torch.Tensor:
    w, s = (b, h) if bool(b <= h) else (h, b)
    n = torch.arange(1, 60, 2, dtype=torch.float64)
    return s * w ** 3 / 3.0 * (1.0 - 192.0 / math.pi ** 5 * w / s * (torch.tanh(n * math.pi * s / (2.0 * w))
                                                                      / n ** 5).sum())


def _rectangle(x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    b, h = x
    k = torch.full((), 5.0 / 6.0, dtype=torch.float64)
    return (torch.stack([b * h, b * h ** 3 / 12.0, h * b ** 3 / 12.0, _torsion_of_a_rectangle(b, h), k, k]),
            _CORNERS * torch.stack([h, b]))


def _tube(x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    d, t = x
    i = d - 2.0 * t
    m = i / d
    I = math.pi * (d ** 4 - i ** 4) / 64.0
    k = 6.0 * (1.0 + m * m) ** 2 / (7.0 * (1.0 + m * m) ** 2 + 20.0 * m * m)
    a = math.pi * torch.arange(16, dtype=torch.float64) / 8.0
    return (torch.stack([math.pi * (d * d - i * i) / 4.0, I, I, 2.0 * I, k, k]),
            0.5 * d * torch.stack([torch.cos(a), torch.sin(a)], dim=1))


def _rod(x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    return _tube(torch.stack([x[0], 0.5 * x[0]]))


def _box(x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    b, h, t = x
    bi, hi, bm, hm = b - 2.0 * t, h - 2.0 * t, b - t, h - t

    def factor(b: torch.Tensor, h: torch.Tensor) -> torch.Tensor:
        inertia, a = h * h * (h + 3.0 * b) / 6.0, b * h / 4.0 + h * h / 8.0
        energy = h * h * b ** 3 / 24.0 + 2.0 * (a * a * h - a * h ** 3 / 12.0 + h ** 5 / 320.0)
        return inertia ** 2 / (energy * 2.0 * (b + h))
    return (torch.stack([b * h - bi * hi, (b * h ** 3 - bi * hi ** 3) / 12.0, (h * b ** 3 - hi * bi ** 3) / 12.0,
                         2.0 * t * (bm * hm) ** 2 / (bm + hm), factor(bm, hm), factor(hm, bm)]),
            _CORNERS * torch.stack([h, b]))


@dataclass(frozen=True)
class Family:
    """Sections of one kind. ``sizes``: their names; ``values``: sizes → ([A, Iz, Iy, J, ky, kz], corners (n, 2)) in
    torch, for sections with two axes of symmetry whose middle is on the reference line; ``section``: the same as a
    :class:`~toporlogy.fem.frame.Section`."""

    sizes: tuple[str, ...]
    values: Callable[[torch.Tensor], tuple[torch.Tensor, torch.Tensor]]
    section: Callable[..., Section]


FAMILIES: dict[str, Family] = {
    "rectangle": Family(("b", "h"), _rectangle, Section.rectangle), "tube": Family(("d", "t"), _tube, Section.tube),
    "rod": Family(("d",), _rod, Section.tube), "box": Family(("b", "h", "t"), _box, Section.box)}


@dataclass(frozen=True)
class SizedGroup:
    """Members that share a section. ``family``: a name of :data:`FAMILIES` or a :class:`Family`; ``ranges``: size →
    (lowest, highest); ``given``: sizes that are not designed."""

    name: str
    family: str | Family
    members: Sequence[int]
    ranges: Mapping[str, tuple[float, float]]
    given: Mapping[str, float] = field(default_factory=dict)

    @property
    def kind(self) -> Family:
        return self.family if isinstance(self.family, Family) else FAMILIES[self.family]


class SizedFrame:
    """A frame whose sections are designed. ``frame``: with its supports, loads and masses; its own sections are
    replaced. Every member belongs to one group. ``names``: ``<group>.<size>`` in the order of the design."""

    def __init__(self, frame: Frame, groups: Sequence[SizedGroup]) -> None:
        self.frame, self.groups = frame, list(groups)
        m = len(frame.members)
        of = np.full(m, -1)
        self.names: list[str] = []
        self.lower: list[float] = []
        self.upper: list[float] = []
        self._place: list[list[int | float]] = []                       # size → number of the design, or its value
        for g, q in enumerate(self.groups):
            if isinstance(q.family, str) and q.family not in FAMILIES:
                raise ValueError(f"{q.name}: family {q.family!r} is none of {sorted(FAMILIES)}")
            e = np.unique(np.asarray(q.members, np.int64))
            if not len(e) or e.min() < 0 or e.max() >= m or (of[e] >= 0).any():
                raise ValueError(f"{q.name}: every member of the {m} belongs to one group")
            of[e] = g
            if sorted([*q.ranges, *q.given]) != sorted(q.kind.sizes):
                raise ValueError(f"{q.name}: every size of {', '.join(q.kind.sizes)} is designed or given, once")
            place: list[int | float] = []
            for s in q.kind.sizes:
                if s in q.given:
                    place.append(float(q.given[s]))
                    continue
                lo, hi = (float(v) for v in q.ranges[s])
                if not 0.0 < lo < hi < math.inf:
                    raise ValueError(f"{q.name}.{s}: 0 < lowest < highest is required")
                place.append(len(self.names))
                self.names.append(f"{q.name}.{s}")
                self.lower.append(lo)
                self.upper.append(hi)
            self._place.append(place)
        if (of < 0).any():
            raise ValueError(f"member {int(np.argmin(of))} belongs to no group")
        if not self.names:
            raise ValueError("no size is designed")
        self.group_of = of
        frame.sections = [self._section(g, np.array(self.upper)) for g in range(len(self.groups))]
        frame.section_of = of.copy()
        self.cases = frame.cases()
        self.at: np.ndarray | None = None
        self.resize(0.5 * (np.array(self.lower) + np.array(self.upper)))

    not_the_model = ("at",)

    def sizes(self, g: int, p: Any) -> list[Any]:
        """The sizes of group ``g`` for the numbers ``p`` of the design (array or tensor)."""
        return [p[k] if isinstance(k, int) else k for k in self._place[g]]

    def _section(self, g: int, p: np.ndarray) -> Section:
        return self.groups[g].kind.section(*(float(v) for v in self.sizes(g, p)))

    def resize(self, p: Any) -> Frame:
        """The frame with the sizes ``p``."""
        q = np.asarray(p, float)
        if self.at is None or not np.array_equal(q, self.at):
            self.frame.resize([self._section(g, q) for g in range(len(self.groups))])
            self.at = q.copy()
        return self.frame

    def values(self, g: int, p: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """([A, Iz, Iy, J, ky, kz], corners) of group ``g``, differentiable by ``p``."""
        x = torch.stack([v if isinstance(v, torch.Tensor) else torch.tensor(v, dtype=torch.float64)
                         for v in self.sizes(g, p)])
        return self.groups[g].kind.values(x)

    def _strips(self, g: int, k: int, p: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Diagonals of the compliance and of the mass per length of a member with material ``k``, and E A."""
        f, m = self.frame, self.frame.materials[k]
        A, Iz, Iy, J, ky, kz = self.values(g, p)[0]
        E, G, r = float(m.E), float(m.E) / (2.0 * (1.0 + float(m.nu))), float(m.rho)
        S = torch.stack([1.0 / (E * A), 1.0 / (G * ky * A), 1.0 / (G * kz * A), 1.0 / (G * J), 1.0 / (E * Iy),
                         1.0 / (E * Iz)])
        I = r * torch.stack([A, A, A, Iy + Iz, Iy, Iz])
        at = torch.from_numpy(_PLANE) if f.plane else torch.arange(6)
        return S[at], I[at], E * A

    def changes(self, p: np.ndarray) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
        """For every number of the design (dK, dM, df) of all members (:meth:`Frame.change_of_members`)."""
        f = self.resize(p)
        n, m, c = len(self.names), len(f.members), f.c
        dS, dI, dEA = np.zeros((n, m, c)), np.zeros((n, m, c)), np.zeros((n, m))
        x = torch.from_numpy(np.asarray(p, float))
        for g in range(len(self.groups)):
            if not any(isinstance(k, int) for k in self._place[g]):
                continue
            for k in range(len(f.materials)):
                e = np.flatnonzero((self.group_of == g) & (f.material_of == k))
                if not len(e):
                    continue
                parts = torch.autograd.functional.jacobian(lambda q, g=g, k=k: self._strips(g, k, q), x)
                s, i, a = (v.numpy() for v in parts)
                dS[:, e] = np.where((f.is_bar[e][:, None]) | (~f.shear[e][:, None] & np.isin(
                    np.arange(c), [1] if f.plane else [1, 2])), 0.0, s.T[:, None])
                dI[:, e], dEA[:, e] = i.T[:, None], a[:, None]
        eye = np.eye(c)
        return [f.change_of_members(dS[j][:, :, None] * eye, dI[j][:, :, None] * eye, dEA[j], self.cases)
                for j in range(n)]


# ------------------------------------------------------------------------------------------------ autograd
class _Members(torch.autograd.Function):
    """p → (K, M) (m, 2c, 2c) and the end forces of the loads along the members (m, 2c, cases), in local axes."""

    @staticmethod
    def forward(ctx: Any, p: torch.Tensor, model: SizedFrame) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        q = p.detach().numpy().copy()
        f = model.resize(q)
        ctx.q, ctx.model = q, model
        load = np.stack([f._member_loads(k) for k in model.cases], axis=2)
        return torch.from_numpy(f.K_local.copy()), torch.from_numpy(f.M_local.copy()), torch.from_numpy(load)

    @staticmethod
    def backward(ctx: Any, gK: torch.Tensor, gM: torch.Tensor, gf: torch.Tensor) -> tuple[Any, None]:
        a, b, c = (g.numpy() for g in (gK, gM, gf))
        return torch.tensor([float((a * dK).sum() + (b * dM).sum() + np.einsum("mik,kmi->", c, df))
                             for dK, dM, df in ctx.model.changes(ctx.q)], dtype=torch.float64), None


class _Solve(torch.autograd.Function):
    """(K, f) → U (n, cases) with the supports and the nodal loads of the frame."""

    @staticmethod
    def forward(ctx: Any, K: torch.Tensor, f: torch.Tensor, model: SizedFrame, extra: np.ndarray) -> torch.Tensor:
        fr = model.frame
        red = fr.reduce(model.cases)
        A = sp.csc_matrix(red.reduce_matrix(fr.stiffness()))
        F = fr.loads()[1] + extra
        lu = spla.splu(A)
        U0 = np.asarray(red.u0) if red.u0.ndim == 2 else np.repeat(np.asarray(red.u0)[:, None], F.shape[1], axis=1)
        U = np.asarray(red.T @ lu.solve(np.asarray(red.T.T @ (F - fr.stiffness() @ U0)))) + U0
        ctx.model, ctx.red, ctx.lu, ctx.U = model, red, lu, U
        return torch.from_numpy(U)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, None, None]:
        fr = ctx.model.frame
        L = np.asarray(ctx.red.T @ ctx.lu.solve(np.asarray(ctx.red.T.T @ g.numpy())))
        ue, le = (np.einsum("mij,mjk->mik", fr.turn, V[fr.numbers]) for V in (ctx.U, L))
        return torch.from_numpy(-np.einsum("mik,mjk->mij", le, ue)), torch.from_numpy(le), None, None


def member_matrices(ctx: EvalContext, who: str) -> tuple[SizedFrame, torch.Tensor, torch.Tensor, torch.Tensor]:
    """The model and its member matrices (K, M, end forces of the loads) for the design of ``ctx``, differentiable by
    it, once for all responses. ``who`` asks, for the message when the physics is another one."""
    if not isinstance(ctx.physics, SizingPhysics):
        raise ValueError(f"{who} needs the physics SizingPhysics, got {type(ctx.physics).__name__}")
    model = ctx.physics.model
    if "members" not in ctx.extra:
        ctx.extra["members"] = _Members.apply(ctx.E.reshape(-1), model)
    K, M, f = ctx.extra["members"]
    return model, K, M, f


class SizingPhysics:
    """Physics of a ``Study`` whose variables are the sizes of ``model``: ``solve(p, F)`` → U (n, cases). The loads are
    those of the frame; ``F`` adds nodal forces to them."""

    name = "sizing"
    assumes = ("linear_elastic", "small_displacements", "quasi_static")

    def __init__(self, model: SizedFrame) -> None:
        self.model, self.state_dofs, self.n_solves = model, model.frame.n, 0

    @contextmanager
    def at_rest(self) -> Iterator[None]:
        """The frame with the middle of all ranges, whatever design it has now: what a digest of the model is taken of
        (:func:`~toporlogy.optimization.contract.model_digest`)."""
        m, now = self.model, self.model.at
        m.resize(0.5 * (np.array(m.lower) + np.array(m.upper)))
        try:
            yield
        finally:
            if now is not None:
                m.resize(now)

    def total_load(self, p: torch.Tensor, F: Any) -> torch.Tensor:
        """(n, cases) all loads, with the weights of the present sizes."""
        fr = self.model.frame
        f = _Members.apply(p, self.model)[2]
        nodal = np.zeros((fr.n, len(self.model.cases)))
        for k, case in enumerate(self.model.cases):
            for at, v in fr.nodal.get(case, []):
                np.add.at(nodal[:, k], at, v)
        fe = torch.einsum("mji,mjk->mik", torch.from_numpy(fr.turn), f)
        out = torch.from_numpy(nodal + np.asarray(F, float))
        return out.index_put((torch.from_numpy(fr.numbers.reshape(-1)),), fe.reshape(-1, fe.shape[2]), accumulate=True)

    def solve(self, p: torch.Tensor, F: Any) -> torch.Tensor:
        self.n_solves += 1
        K, _, f = _Members.apply(p, self.model)
        out: torch.Tensor = _Solve.apply(K, f, self.model, np.asarray(F, float))
        return out


# ------------------------------------------------------------------------------------------------ responses
class FrameMass(Response):
    """Mass of the members, ∫ρA dx, plus ``extra``."""

    name = "mass"
    meaning = Meaning("mass")

    def __init__(self, extra: float = 0.0) -> None:
        self.extra = float(extra)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if not isinstance(ctx.physics, SizingPhysics):
            raise ValueError("FrameMass needs the physics SizingPhysics")
        m, p = ctx.physics.model, ctx.E.reshape(-1)
        fr = m.frame
        rho = np.array([float(fr.materials[k].rho) for k in fr.material_of])
        w = np.bincount(m.group_of, rho * fr.L, minlength=len(m.groups))
        return sum((float(w[g]) * m.values(g, p)[0][0] for g in range(len(m.groups))),
                   start=torch.tensor(self.extra, dtype=torch.float64))


class FrameStress(LocalField):
    """|σ| over ``limit`` at the corners of the sections, at ``places`` along every member (0 at its first end, 1 at its
    second), for every load case: (members · places · corners, cases) of ``members`` (default all). The square root is
    rounded off at 1e-6 of the limit. A bar has one value, its axial stress, at all of them."""

    name, needs = "stress", frozenset({"u"})

    def __init__(self, limit: float, places: Sequence[float] = (0.0, 0.5, 1.0), members: Any = None) -> None:
        if not limit > 0.0 or not len(places) or min(places) < 0.0 or max(places) > 1.0:
            raise ValueError("limit > 0 and places from 0 to 1 are required")
        self.limit, self.places = float(limit), tuple(float(v) for v in places)
        self.members = None if members is None else np.unique(np.asarray(members, np.int64))

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if ctx.U is None:
            raise ValueError("FrameStress needs U")
        model, K, _, f = member_matrices(ctx, "FrameStress")
        fr, p, c = model.frame, ctx.E.reshape(-1), model.frame.c
        u = torch.einsum("mij,mjk->mik", torch.from_numpy(fr.turn), ctx.U[torch.from_numpy(fr.numbers)])
        p2 = (torch.einsum("mij,mjk->mik", K, u) - f)[:, c:]
        out = []
        for g in range(len(model.groups)):
            e = np.flatnonzero(model.group_of == g)
            e = e if self.members is None else np.intersect1d(e, self.members)
            if not len(e):
                continue
            (A, Iz, Iy, *_), corner = model.values(g, p)
            for s in self.places:
                q = self._forces(model, p, e, s, p2[torch.from_numpy(e)])
                N, Mz = q[:, 0], q[:, -1]
                y, z = corner[:, 0], corner[:, 1]
                v = N[:, None] / A - Mz[:, None] / Iz * y[None, :, None]
                if not fr.plane:
                    v = v + q[:, 4][:, None] / Iy * z[None, :, None]
                out.append(torch.sqrt((v / self.limit) ** 2 + 1e-12).reshape(-1, v.shape[2]))
        return torch.cat(out)

    def _forces(self, model: SizedFrame, p: torch.Tensor, e: np.ndarray, s: float, p2: torch.Tensor) -> torch.Tensor:
        """Section forces (len(e), c, cases) at the share ``s`` of the length (:meth:`FrameSolution.forces`)."""
        from toporlogy.fem.frame import _G, _carry
        fr = model.frame
        L = fr.L[e]
        q = torch.einsum("mji,mjk->mik", torch.from_numpy(_carry(L * (1.0 - s), fr.plane)), p2)
        add = torch.zeros_like(q)
        for k, case in enumerate(model.cases):
            for line in fr.lines.get(case, []):
                for x, w in zip(*_G[2], strict=True):
                    t = s + 0.5 * (1.0 - s) * (1.0 + x)
                    if line.field is None:
                        load = torch.from_numpy(line.q1[e] + t * (line.q2[e] - line.q1[e]))
                    else:                                                                # a weight follows the sizes
                        g = int(model.group_of[e[0]])
                        d = torch.stack([model._strips(g, int(k2), p)[1] for k2 in fr.material_of[e]])
                        load = d * torch.from_numpy(line.field[e])
                    R = torch.from_numpy(_carry((t - s) * L, fr.plane) * (0.5 * w * (1.0 - s) * L)[:, None, None])
                    add[:, :, k] = add[:, :, k] + torch.einsum("mji,mj->mi", R, load)
        out = q + add
        rod = torch.from_numpy(fr.is_bar[e])
        keep = torch.ones_like(out)
        keep[rod, 1:] = 0.0
        return out * keep


class _Lowest(torch.autograd.Function):
    """(K, M) → the n smallest ω² of the frame with its supports."""

    @staticmethod
    def forward(ctx: Any, K: torch.Tensor, M: torch.Tensor, model: SizedFrame, n: int) -> torch.Tensor:
        fr = model.frame
        f, V = fr.modes(n)
        ctx.lam = (2.0 * np.pi * f) ** 2
        V = V.reshape(fr.n if not fr.places else len(fr.X) * fr.c, -1)
        ctx.V = np.einsum("mij,mjk->mik", fr.turn, V[fr.numbers])
        return torch.from_numpy(ctx.lam)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, None, None]:
        w = g.numpy()
        return (torch.from_numpy(np.einsum("k,mik,mjk->mij", w, ctx.V, ctx.V)),
                torch.from_numpy(-np.einsum("k,mik,mjk->mij", w * ctx.lam, ctx.V, ctx.V)), None, None)


class FrameFrequency(Response):
    """p-norm of (f_min/f_i)² over the ``n_modes`` lowest frequencies, for a constraint with ``upper`` 1: they are all
    above ``f_min``. ``last``: the frequencies of the last evaluation. Frames with hinges are not taken: their modes
    come without the rotations of the hinged ends."""

    name = "frequency_ratio"
    meaning = Meaning("1", assumes=("linear_vibration", "whole_clusters"))
    not_the_model = ("last",)

    def __init__(self, f_min: float, n_modes: int = 4, p: float = 8.0) -> None:
        if not f_min > 0.0 or n_modes < 1 or not p >= 1.0:
            raise ValueError("f_min > 0, n_modes >= 1 and p >= 1 are required")
        self.f_min, self.n_modes, self.p = float(f_min), int(n_modes), float(p)
        self.last = np.zeros(0)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        model, K, M, _ = member_matrices(ctx, "FrameFrequency")
        if model.frame.places:
            raise ValueError("FrameFrequency: a frame with hinges is not supported")
        lam: torch.Tensor = _Lowest.apply(K, M, model, self.n_modes)
        if not bool((lam > 0.0).all()):
            raise ValueError("the frame has a rigid motion: a lowest frequency needs supports")
        self.last = np.sqrt(lam.detach().numpy()) / (2.0 * np.pi)
        r = (2.0 * math.pi * self.f_min) ** 2 / lam
        return (r ** self.p).sum() ** (1.0 / self.p)


def sizing_study(model: SizedFrame, objective: Response, constraints: Sequence[Constraint], optimizer: Any,
                 loads: Any = None, **options: Any) -> Study:
    """The ``Study`` of ``model`` under the loads of its frame, and nodal ``loads`` (n, cases) in addition. Its design
    vector is in [0, 1]ⁿ; ``study.interp`` gives the sizes in the order of ``model.names``. ``options`` go to
    ``Study``."""
    d: Any = VariableDomain(len(model.names), model.frame.n)
    F = np.zeros((model.frame.n, len(model.cases))) if loads is None else np.asarray(loads, float)
    return Study(d, SizingPhysics(model), F, Chain([Embed(d)]), VariableRange(model.lower, model.upper), objective,
                 constraints, optimizer, **options)
