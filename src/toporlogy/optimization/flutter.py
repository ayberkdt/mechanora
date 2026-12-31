"""Wings that are designed for the air: how far the speeds of flutter and of divergence lie above those that are asked
for (``docs/foundations/prereg/FD_E07_wings_as_a_design.md``).

:class:`DesignedWing` puts a designed structure into a stream: a frame with designed sections
(:class:`~toporlogy.optimization.sizing.SizedFrame`) or a shell with designed plies
(:class:`~toporlogy.optimization.laminate_design.LaminateModel`). The outline of the wing, and with it the air, stays as
it is: what the panels do to each other is calculated once. :class:`SpeedRatio` is a response of a ``Study``.

**What is looked for.** The lowest natural modes of the present design are put into the stream, and the motions that
grow are counted at the given speeds (:meth:`~toporlogy.fem.aeroelastic.Aeroelastic.flutter`). Every edge between two of
them is then moved to where the whole structure has it, without a choice of modes
(:meth:`~toporlogy.fem.flexible_wing.FlexibleWing.whole`), and the speeds of divergence are those of the whole structure
as well. The value is the p-norm of (U₀/U_i)² over all of them, U₀ the speed that is asked for: 1 or less means that
none lies below U₀. So a second motion is seen before it becomes the first one, and the order of the two does not make
a kink.

What the panels see of the motion of a frame depends a little on the shear that its members give way to; it is taken for
the sizes in the middle of their ranges and kept, so that the air knows nothing of the design.

**Derivatives** are those of the edges, dU = Re κ yᴴ (dK − ω² dM) x (:class:`~toporlogy.fem.aeroelastic.EdgeChange`), by
the matrices of members or the forms of the shell, which are differentiated by the design in torch.

**Where there is none.** A motion that begins to grow at a speed where none did before, a hump that rises through the
axis, enters the value with a jump; so does one that passes the highest speed looked at, but there it counts little when
that speed lies well above U₀. :meth:`SpeedRatio.switches` says in which evaluations of a run the motion that comes
first has changed. A flutter speed says nothing about the damping below it; :meth:`DesignedWing.damping` gives that.

This is the linear flutter of a flat, thin wing, without damping of its own unless a loss factor is given. It is no
clearance for flight, and the design that is found is not claimed to be the best one of all.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import torch

from toporlogy.fem.aeroelastic import EdgeChange, FlutterReport
from toporlogy.fem.flexible_wing import FlexibleWing, LatticeAir, StripAir
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.optimization.aggregates import pnorm
from toporlogy.optimization.laminate_design import LaminateModel
from toporlogy.optimization.laminate_responses import laminate_state
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.sizing import SizedFrame, member_matrices

__all__ = ["CriticalSpeed", "DesignedWing", "Search", "SpeedRatio"]

_Form = Callable[[EdgeChange], torch.Tensor]


@dataclass(frozen=True)
class CriticalSpeed:
    """``kind`` flutter or divergence, its ``speed`` and ``omega`` [rad/time] for the whole structure, and ``by_modes``
    the speed that the modes gave before."""

    kind: str
    speed: float
    omega: float
    by_modes: float


@dataclass(frozen=True, eq=False)
class Search:
    """What :meth:`DesignedWing.search` has found: ``speeds`` ascending with their ``changes``; ``left_out``: speeds at
    which the modes see a motion begin that the whole structure does not have near them; ``slow``: the same for motions
    below the first reduced frequency at which the air was solved, where the modes see the divergence that the whole
    structure has at rest; ``report``: the count."""

    speeds: list[CriticalSpeed]
    changes: list[EdgeChange]
    left_out: list[float]
    report: FlutterReport
    slow: list[float] = field(default_factory=list)


class DesignedWing:
    """The structure ``model`` under ``air`` of the density ``rho`` (module notes). ``speeds``: where growing motions
    are counted, ascending; the last one is the highest that is looked at. ``modes``: how many natural modes carry the
    search. ``b``, ``k``: as in :meth:`~toporlogy.fem.flexible_wing.FlexibleWing.in_stream`. ``skin``: numbers of the
    elements of a shell that carry the air, default all; they lie flat, and what stands on them, spars and a second
    skin, does not have to. ``loss``: loss factor of the structure (:meth:`~toporlogy.fem.flexible_wing.FlexibleWing.
    whole`), without which a wing with spars can seem to flutter in its own plane."""

    not_the_model = ("n_searches",)

    def __init__(self, model: SizedFrame | LaminateModel, air: LatticeAir | StripAir, rho: float,
                 speeds: Sequence[float], modes: int = 8, b: float | None = None,
                 k: Sequence[float] | None = None, skin: Any = None, loss: float = 0.0) -> None:
        U = np.asarray(speeds, float).reshape(-1)
        if len(U) < 2 or U[0] <= 0.0 or (np.diff(U) <= 0.0).any():
            raise ValueError("speeds: at least two, > 0 and ascending, are required")
        if not rho > 0.0 or not 0.0 <= loss < 1.0:
            raise ValueError("rho > 0 and 0 <= loss < 1 are required")
        self.model, self.air, self.rho, self.speeds = model, air, float(rho), U
        self.modes, self.b, self.k, self.loss = int(modes), b, k, float(loss)
        if isinstance(model, SizedFrame):
            self.base = FlexibleWing(model.frame, air)
        elif isinstance(model, LaminateModel):
            sh = model.shell
            which = np.arange(sh.mesh.ne) if skin is None else np.asarray(skin)
            faces = sh.mesh.facets[np.flatnonzero(which) if which.dtype == bool else which.astype(np.int64)]
            size = float(np.ptp(sh.mesh.nodes, axis=0).max())
            if not len(faces) or np.ptp(sh.mesh.nodes[np.unique(faces), 2]) > 1e-9 * size:
                raise ValueError("the shell of a wing lies flat in a plane z = constant; of a wing with spars give the "
                                 "elements of its skin")
            self.base = FlexibleWing(sh, air, ("Q4", faces))
        else:
            raise TypeError(f"model: a SizedFrame or a LaminateModel, got {type(model).__name__}")
        self.n_searches = 0

    # ------------------------------------------------------------------ the structure
    def structure(self, ctx: EvalContext, who: str) -> tuple[StructuralModel, _Form]:
        """K and M of the design of ``ctx``, and the differentiable form Re κ yᴴ ((1 + ig) K − ω² M) x of an edge."""
        if isinstance(self.model, SizedFrame):
            model, K, M, _ = member_matrices(ctx, who)
            if model is not self.model:
                raise ValueError("the wing belongs to another frame than the study")
            fr = model.resize(ctx.E.detach().numpy().reshape(-1))
            s = structural_model(fr)

            def members(e: EdgeChange) -> torch.Tensor:
                y, x = (np.einsum("mij,mj->mi", fr.turn, s.on_all(v)[fr.numbers]) for v in (e.left, e.right))
                W = e.factor * np.einsum("mi,mj->mij", y.conj(), x)
                on_K, on_M = (torch.from_numpy(np.real(c * W)) for c in (e.stiff, 1.0))
                return (on_K * K - e.omega ** 2 * on_M * M).sum()
            return s, members
        lam, sections = laminate_state(ctx, who)
        if lam is not self.model:
            raise ValueError("the wing belongs to another shell than the study")
        if sections.I is None:
            raise ValueError("flutter needs the density rho of every ply material")
        sh, C, I = lam.shell, lam.elements(sections.C), lam.elements(sections.I)

        def shell(e: EdgeChange) -> torch.Tensor:
            def pairs(c: complex) -> np.ndarray:
                """Four real vectors v whose forms add up to Re c zᵀ A x with the ``signs``."""
                z, x = c * e.factor * e.left.conj(), np.asarray(e.right, complex)
                t = math.sqrt(float(np.linalg.norm(x)) / float(np.linalg.norm(z)))                   # both of one size
                z, x = z * t, x / t
                full = np.zeros((sh.ndof, 4))
                full[sh.free] = np.column_stack([z.real + x.real, z.real - x.real, z.imag + x.imag, z.imag - x.imag])
                return full
            signs = torch.tensor([0.25, -0.25, -0.25, 0.25], dtype=torch.float64)
            on_M = pairs(1.0)
            on_K = on_M if e.stiff == 1.0 else pairs(e.stiff)
            return (signs * (sh.stiffness_form(C, on_K) - e.omega ** 2 * sh.mass_form(I, on_M))).sum()
        return self._shell(C.detach().numpy(), I.detach().numpy()), shell

    def _shell(self, C: np.ndarray, I: np.ndarray) -> StructuralModel:
        assert isinstance(self.model, LaminateModel)
        sh = self.model.shell
        K, whole = sh.factorized(1.0, C)[0], sh.mass_matrix(1.0, I)
        M = whole[sh.free][:, sh.free].tocsr()
        return StructuralModel(K, 0.5 * (M + M.T), whole, sh.free, sh.mesh.nodes, 6, *sh.elimination(K))

    def wing(self, design: Any) -> FlexibleWing:
        """The wing for a :class:`StructuralModel` or for the values of the design variables."""
        if isinstance(design, StructuralModel):
            s = design
        elif isinstance(self.model, SizedFrame):
            s = structural_model(self.model.resize(np.asarray(design, float)))
        else:
            z = self.model.state(torch.as_tensor(np.asarray(design, float)))
            if z.I is None:
                raise ValueError("flutter needs the density rho of every ply material")
            s = self._shell(self.model.elements(z.C).numpy(), self.model.elements(z.I).numpy())
        w = copy.copy(self.base)
        w.s, w._K = s, None
        return w

    # ------------------------------------------------------------------ the speeds
    def search(self, design: Any) -> Search:
        """All speeds at which a motion begins to grow or the wing turns away, up to the highest one looked at."""
        self.n_searches += 1
        w = self.wing(design)
        a = w.in_stream(self.modes, self.b, self.k, damping=0.5 * self.loss)
        r = a.flutter(self.rho, self.speeds)
        low = self.speeds
        while r.counts[0] and len(low) < len(self.speeds) + 8:                  # it grows at the lowest speed already
            low = np.concatenate([[0.6 * low[0]], low])
            r = a.flutter(self.rho, low)
        if r.counts[0]:
            raise ValueError(f"a motion grows at every speed from {low[0]:.3g} on" + ("" if self.loss else "; a small "
                             "loss factor of the structure ends that if the air hardly feels the motion"))
        found: list[tuple[CriticalSpeed, EdgeChange]] = []
        left_out: list[float] = []
        slow: list[float] = []
        ref, solved = w._reduced(self.b, self.k)
        for c in r.points:
            if c.begins and c.kind == "flutter":
                try:
                    e = w.whole(c, self.rho, self.b, self.k, loss=self.loss)
                except ValueError:
                    (slow if len(solved) and c.omega * ref < solved[1] * c.speed else left_out).append(c.speed)
                    continue
                if not any(abs(e.speed / q.speed - 1.0) + abs(e.omega / q.omega - 1.0) < 1e-9 for _, q in found):
                    found.append((CriticalSpeed("flutter", e.speed, e.omega, c.speed), e))
        d = w.divergence(4)
        for i, q in enumerate(d.q):
            U = math.sqrt(2.0 * float(q) / self.rho)
            if self.speeds[-1] >= U:
                found.append((CriticalSpeed("divergence", U, 0.0, U), EdgeChange(
                    U, 0.0, d.free[:, i], d.left[:, i], 0.5 * U / (float(q) * float(d.size[i])), 0.0)))
        found.sort(key=lambda v: v[0].speed)
        return Search([c for c, _ in found], [e for _, e in found], left_out, r, slow)

    def damping(self, design: Any, speeds: Sequence[float], rho: float | None = None) -> np.ndarray:
        """Smallest damping −Re p/|p| of all motions at each of the ``speeds`` (negative: one grows), by the modes."""
        a = self.wing(design).in_stream(self.modes, self.b, self.k, damping=0.5 * self.loss)
        return np.array([a.roots(float(U), self.rho if rho is None else rho).damping.min() for U in speeds])


class SpeedRatio(Response):
    """p-norm of (``required``/U_i)² over the critical speeds of a :class:`DesignedWing` (module notes), for a
    constraint with ``upper`` 1; as an objective it makes the lowest of them large. ``kinds``: which ones count.
    0 when none lies below the highest speed looked at. ``last``: the :class:`Search` of the last evaluation. A motion
    that the modes see begin and the whole structure does not have is an error up to a quarter above ``required``, and
    counted in ``left_out`` beyond."""

    needs: frozenset[str] = frozenset()
    not_the_model = ("last", "left_out", "lowest", "unsure")
    meaning = Meaning("1", "kinks", "where a motion begins to grow that did not before, or passes the highest speed "
                      "looked at", ("small_motion", "air_follows_the_surface", "no_shock_waves"))

    def __init__(self, wing: DesignedWing, required: float, p: float = 8.0,
                 kinds: Sequence[str] = ("flutter", "divergence"), name: str = "speed_ratio") -> None:
        if not required > 0.0 or not p >= 1.0:
            raise ValueError("required > 0 and p >= 1 are required")
        if not kinds or not set(kinds) <= {"flutter", "divergence"}:
            raise ValueError(f"kinds: flutter, divergence or both, got {list(kinds)}")
        if wing.speeds[-1] <= required:
            raise ValueError(f"the highest speed looked at, {wing.speeds[-1]:g}, has to lie above {required:g}")
        self.wing, self.required, self.p, self.kinds, self.name = wing, float(required), float(p), tuple(kinds), name
        self.last: Search | None = None
        self.lowest: list[CriticalSpeed | None] = []
        self.unsure = self.left_out = 0

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        s, form = self.wing.structure(ctx, "SpeedRatio")
        self.last = r = self.wing.search(s)
        near = [u for u in r.left_out if u < 1.25 * self.required]
        if near:
            raise ValueError(f"with {self.wing.modes} modes a motion begins to grow at {near[0]:.4g}, and the whole "
                             "structure has no such edge near it: other modes, other speeds or a finer list k")
        found = [(c, e) for c, e in zip(r.speeds, r.changes, strict=True) if c.kind in self.kinds]
        self.lowest.append(found[0][0] if found else None)
        self.unsure += len(r.report.unsure)
        self.left_out += len(r.left_out)
        if not found:
            return 0.0 * ctx.E.sum()
        U = []
        for _, e in found:
            v = form(e)
            U.append(e.speed + v - v.detach())                             # the value of the edge with its derivative
        return pnorm((self.required / torch.stack(U)) ** 2, self.p)

    def switches(self, jump: float = 0.1) -> list[tuple[int, CriticalSpeed | None, CriticalSpeed | None]]:
        """The evaluations at which the motion that comes first is another one than before: another kind, or a frequency
        that differs by more than the share ``jump``."""
        out = []
        for i, (a, b) in enumerate(zip(self.lowest, self.lowest[1:], strict=False)):
            if (a is None) != (b is None) or a is not None and b is not None and (
                    a.kind != b.kind or abs(a.omega - b.omega) > jump * max(a.omega, b.omega)):
                out.append((i + 1, a, b))
        return out
