"""Sound as a limit or as the aim of a design: the power that gets through a panel or leaves it, the pressure at a
place, the motion of the panel itself (``docs/foundations/prereg/FD_A06_sound_of_a_design.md``).

A frame whose sections are designed (:class:`~toporlogy.optimization.sizing.SizedFrame`) stands beside a fluid that
stays as it is (:class:`~toporlogy.fem.mesh.vibroacoustics.WetStructure`). :class:`SoundingFrame` holds both for a list
of frequencies; :class:`BandSound` is a response of a ``Study`` made of it by
:func:`~toporlogy.optimization.sizing.sizing_study`.

**The fluid once.** With u: motions of the structure, p = Q⁻¹ (r − ω² Aᵀ u) the pressure that they make, the structure
obeys

    [ (1 + iη) K(x) − ω² M(x) − ω² A Q⁻¹ Aᵀ ] u = F − A Q⁻¹ r .

Only the first two matrices depend on the design. The third one, for the wet unknowns alone, and every number that is
asked of the sound, a quadratic form in the wet motions, are calculated once for each frequency. After that a design
costs one small system for each frequency. What was calculated belongs to one fluid: its digest
(:func:`~toporlogy.core.digest.digest` of mesh, media, walls, sources and joints) is taken again before every use, and
another one starts the calculation anew.

**Amplitudes and powers.** Pressures and velocities are peak values of e^{iωt}. The mean square of a pressure is |p|²/2,
its level 10 log₁₀(|p|²/2/p₀²) = 20 log₁₀(|p|/√2/p₀); a power is a mean over the cycle, its level 10 log₁₀(W/W₀). Over a
band powers and mean squares are added, never decibels: the value of a band is the trapezoidal mean over its
frequencies, and the decibels come last. The transmission loss of a band is 10 log₁₀ of the power that comes over the
power that goes on; as something to be made small it has the other sign (:meth:`BandSound.transmission`).

**A band is a list of frequencies.** What a panel does between two of them is not in the value, and a resonance is only
as wide as its loss factor. :func:`between_frequencies` looks at more frequencies for a given design and says what the
list has missed. It does not prove a maximum over the band either.

**Derivatives.** One adjoint solution with the same factors, dJ = −2 Re λᵀ (dS) u, S λ = (∂J/∂u)*. Nothing is
differentiated by differences.

**Not here.** Designs that change the shape of the fluid: a panel gets thicker, and its faces are taken to stay where
they are. That is a small part of a wavelength; the finished panel should be calculated again with its real faces.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg
import scipy.sparse as sp
import torch

from toporlogy.core.digest import digest
from toporlogy.fem.mesh.acoustics import SoundModel
from toporlogy.fem.mesh.locate import locate
from toporlogy.fem.mesh.vibroacoustics import WetStructure
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.optimization.aggregates import aggregate
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.sizing import SizedFrame, member_matrices
from toporlogy.solvers.linear_system import LinearSolver

__all__ = ["BandSound", "BetweenFrequencies", "SoundingFrame", "between_frequencies"]

_LARGEST = 4000


@dataclass(frozen=True, eq=False)
class _Condensed:
    """The fluid at one frequency for the ``wet`` unknowns: ``D`` (n_w, n_w) stands beside −(K − ω² M), ``f`` (n_w,) is
    what the sound does to a structure that is held, ``forms`` (quantities, 1 + n_w, 1 + n_w) hermitian matrices H of
    the values aᴴ H a with a = (1, u_w)."""

    D: np.ndarray
    f: np.ndarray
    forms: np.ndarray


class SoundingFrame:
    """A designed frame and the fluid beside it at ``frequencies`` (module notes).

    ``model``: the frame, ``wet``: a :class:`~toporlogy.fem.mesh.vibroacoustics.WetStructure` of ``model.frame`` with
    its joints and its loss factor. ``force``: a load case of the frame or forces on all its unknowns; they do not
    follow the sizes. ``places``: points in the fluid. ``names``: what can be asked: the mean power of every way of
    :meth:`~toporlogy.fem.mesh.acoustics.SoundField.power` (> 0 what comes in), ``into the fluid at <joint>`` for the
    power that a wet face gives, ``pressure <i>`` for the mean square at a place, ``velocity of <joint>`` for the mean
    square of the velocity across a wet face, mean over the face as well."""

    not_the_model = ("n_condensed", "last")

    def __init__(self, model: SizedFrame, wet: WetStructure, frequencies: Sequence[float], force: Any = None,
                 places: Any = None) -> None:
        f = np.asarray(frequencies, float).reshape(-1)
        if not len(f) or (f <= 0.0).any() or (np.diff(f) <= 0.0).any():
            raise ValueError("frequencies > 0 in ascending order are required")
        if wet.part is not model.frame:
            raise ValueError("wet: the WetStructure of the frame that is designed (model.frame)")
        if not wet.joints:
            raise ValueError("structure and fluid touch nowhere: wet.join() says where")
        if any(v != 0.0 for _, v in wet.fluid._given):
            raise ValueError("a given pressure other than zero is not taken here")
        if isinstance(force, str) and any(line.field is not None for line in model.frame.lines.get(force, [])):
            raise ValueError(f"the loads of {force!r} grow with the weight of the members; give forces on nodes")
        self.model, self.wet, self.frequencies, self.force = model, wet, f, force
        dim = wet.fluid.mesh.dim
        self.places = np.zeros((0, dim)) if places is None else np.asarray(places, float).reshape(-1, dim)
        s = structural_model(model.frame)
        self.n_free = s.K.shape[0]
        if self.n_free > _LARGEST:
            raise ValueError(f"{self.n_free} free unknowns of the frame: at most {_LARGEST} are solved densely")
        wet.s = s
        self._load = wet._force(force)
        A = wet._tie()
        self.wet_unknowns = np.flatnonzero(np.diff(A.indptr))
        self.names: list[str] = []
        self.n_condensed = 0
        self._stored: list[_Condensed] = []
        self._key = ""
        self.last: np.ndarray | None = None
        self._fluid_once()

    # ------------------------------------------------------------------ the fluid
    def _digest(self) -> str:
        f: SoundModel = self.wet.fluid
        om = 2.0 * np.pi * self.frequencies
        layer = f.layer
        return digest({
            "points": f.mesh.points, "cells": f.mesh.cells, "media": [f.rho, f.c, f.loss], "size": f.thickness,
            "around": float(f.around), "frequencies": self.frequencies, "places": self.places,
            "walls": [[w.name, w.facets, [[complex(w.Z(o)).real, complex(w.Z(o)).imag] for o in om]]
                      for w in f.linings],
            "movers": [[m.name, m.b.real, m.b.imag] for m in f.movers],
            "sources": [[n, q.real, q.imag, N] for n, _, q, N in f.sources],
            "given": [n for n, _ in f._given],
            "layer": [] if layer is None else [layer.cells, layer.lo, layer.hi, layer.ends],
            "joints": [[j.name, j.A.data, j.A.indices, j.A.indptr] for j in self.wet.joints]})

    def _fluid_once(self) -> None:
        key = self._digest()
        if key == self._key:
            return
        self._stored = [self._condense(float(f)) for f in self.frequencies]
        self._key, self.n_condensed = key, self.n_condensed + 1

    def _condense(self, frequency: float) -> _Condensed:
        wet, fluid, on = self.wet, self.wet.fluid, self.wet_unknowns
        omega, parts, Q, free, fixed, _, _, A, r = wet._halves(frequency)
        n = len(on)
        At = np.asarray(A[on][:, free].todense()).T
        q = sp.csr_matrix(Q[free][:, free])
        solver = LinearSolver(q, "complex_symmetric" if np.iscomplexobj(q) else "symmetric_indefinite", "direct")
        x = solver.solve(np.column_stack([r[free], -omega ** 2 * At]).astype(complex)).x
        G = np.zeros((fluid.n, 1 + n), complex)                                                          # p = G (1, u)
        G[free] = x
        Aw = sp.csr_matrix(A[on])
        AG = np.asarray(Aw @ G)
        names, forms = [], []

        def add(name: str, H: np.ndarray) -> None:
            names.append(name)
            forms.append(0.5 * (H + H.conj().T))
        one = np.zeros(1 + n)
        one[0] = 1.0
        for name, b in [*((m.name, m.b) for m in fluid.movers), *((k, s * N) for k, _, s, N in fluid.sources)]:
            add(name, 0.5 * np.outer(one, b.conj() @ G))
        for name, part in parts.items():
            if np.iscomplexobj(part):
                add(name, 0.5j / omega * (G.conj().T @ (part @ G)))                     # −½/ω Im of the form itself
        for j in wet.joints:
            Aj = self._on_wet(j.A)
            C = np.zeros((1 + n, 1 + n), complex)
            C[1:] = -0.5j * omega * np.asarray(Aj @ G)
            add(f"into the fluid at {j.name}", C)
        if len(self.places):
            at = locate(fluid.mesh, self.places)
            if (at.cell < 0).any():
                raise ValueError(f"{int((at.cell < 0).sum())} of the places lie outside the fluid")
            N = fluid.mesh.ref.shape(at.xi)
            for i, c in enumerate(at.cell):
                g = N[i] @ G[fluid.mesh.cells[c]]
                add(f"pressure {i}", 0.5 * np.outer(g.conj(), g))
        for j in wet.joints:
            V = np.zeros((1 + n, 1 + n), complex)
            V[1:, 1:] = 0.5 * omega ** 2 * self._mean_square(j)
            add(f"velocity of {j.name}", V)
        self.names = names
        return _Condensed(-AG[:, 1:], -AG[:, 0], np.stack(forms))

    def _on_wet(self, A: Any) -> sp.csr_matrix:
        """Rows of the wet unknowns of a matrix over all unknowns of the frame."""
        s = self.wet.s
        return sp.csr_matrix(A[s.free] if s.follow is None else sp.csr_matrix(s.follow).T @ A)[self.wet_unknowns]

    def _mean_square(self, j: Any) -> np.ndarray:
        """V with uᵀ V u the mean over the wet face of the square of the motion across it."""
        fg, _ = self.wet.fluid.problem.facet_geometry(j.facets)
        d, s = fg.x.shape[-1], self.wet.s
        unit = np.zeros((self.n_free, len(self.wet_unknowns)))
        unit[self.wet_unknowns, np.arange(len(self.wet_unknowns))] = 1.0
        U = s.on_all(unit)
        B = np.stack([j.motion(U[:, k], fg.x.reshape(-1, d), fg.normal.reshape(-1, d)) for k in range(U.shape[1])], 1)
        w = fg.dS.reshape(-1)
        return np.asarray((B.T * w) @ B / w.sum())

    # ------------------------------------------------------------------ the frame
    def _systems(self) -> Any:
        """For every frequency (condensed fluid, factors of the system, a = (1, u_w), u on the free unknowns) with the
        present sections of the frame. ``wet`` answers for the same design afterwards."""
        self.wet.s = s = structural_model(self.model.frame)
        K, M, on = s.K.toarray(), s.M.toarray(), self.wet_unknowns
        for f, c in zip(self.frequencies, self._stored, strict=True):
            S = (1.0 + 1j * self.wet.loss) * K - (2.0 * np.pi * f) ** 2 * M
            S[np.ix_(on, on)] -= c.D
            b = self._load.copy()
            b[on] += c.f
            lu = scipy.linalg.lu_factor(S, check_finite=False)
            u = scipy.linalg.lu_solve(lu, b, check_finite=False)
            u = u + scipy.linalg.lu_solve(lu, b - S @ u, check_finite=False)
            yield s, c, lu, np.concatenate([[1.0], u[on]]), u

    def values(self, p: Any) -> np.ndarray:
        """(frequencies, names) of all quantities for the sizes ``p``, without derivatives."""
        self._fluid_once()
        self.model.resize(np.asarray(p, float))
        return np.array([np.real(np.einsum("i,qij,j->q", a.conj(), c.forms, a)) for _, c, _, a, _ in self._systems()])

    def value(self, p: Any, name: str) -> np.ndarray:
        """One of ``names`` at every frequency."""
        return self.values(p)[:, self.number(name)]

    def number(self, name: str) -> int:
        if name not in self.names:
            raise ValueError(f"{name!r} is none of {', '.join(self.names)}")
        return self.names.index(name)

    def at(self, frequencies: Sequence[float]) -> SoundingFrame:
        """The same frame and fluid at other frequencies."""
        return SoundingFrame(self.model, self.wet, frequencies, self.force, self.places if len(self.places) else None)

    def table(self, ctx: EvalContext) -> torch.Tensor:
        """(frequencies, names) for the design of ``ctx``, with derivatives, once for all responses."""
        key = f"sound {id(self)}"
        if key not in ctx.extra:
            model, K, M, _ = member_matrices(ctx, "BandSound")
            if model is not self.model:
                raise ValueError("the sound belongs to another frame than the study")
            self._fluid_once()
            model.resize(ctx.E.detach().numpy().reshape(-1))
            ctx.extra[key] = _Table.apply(K, M, self)
            self.last = ctx.extra[key].detach().numpy().copy()
        out: torch.Tensor = ctx.extra[key]
        return out


class _Table(torch.autograd.Function):
    """(K, M) of the members → (frequencies, quantities). The frame holds these members already."""

    @staticmethod
    def forward(ctx: Any, K: torch.Tensor, M: torch.Tensor, owner: SoundingFrame) -> torch.Tensor:
        ctx.owner, ctx.kept, out = owner, [], []
        for s, c, lu, a, u in owner._systems():
            out.append(np.real(np.einsum("i,qij,j->q", a.conj(), c.forms, a)))
            ctx.kept.append((c, lu, a, u))
            ctx.structure = s
        return torch.from_numpy(np.array(out))

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, None]:
        owner, s, fr, w = ctx.owner, ctx.structure, ctx.owner.model.frame, g.numpy()
        gK = np.zeros((len(fr.members), *fr.K_local.shape[1:]))
        gM = np.zeros_like(gK)
        for i, (c, lu, a, u) in enumerate(ctx.kept):
            if not np.any(w[i]):
                continue
            h = (np.tensordot(w[i], c.forms, 1) @ a)[1:]
            b = np.zeros(owner.n_free, complex)
            b[owner.wet_unknowns] = h.conj()
            lam = scipy.linalg.lu_solve(lu, b, trans=1, check_finite=False)
            le, ue = (np.einsum("mij,mj->mi", fr.turn, s.on_all(v)[fr.numbers]) for v in (lam, u))
            both = np.einsum("mi,mj->mij", le, ue)
            gK -= 2.0 * np.real((1.0 + 1j * owner.wet.loss) * both)
            gM += 2.0 * (2.0 * np.pi * owner.frequencies[i]) ** 2 * np.real(both)
        return torch.from_numpy(gK), torch.from_numpy(gM), None


# ------------------------------------------------------------------------------------------------ responses
class BandSound(Response):
    """One quantity of a :class:`SoundingFrame` over a band.

    ``what``: one of ``sound.names``; ``sign``: −1 for a power that leaves (those are negative there). ``band``: lowest
    and highest frequency, default all of the list. ``kind``: "mean" over the band (trapezoidal, a single frequency
    counts alone), or an aggregate of the values, "max", "pnorm", "ks" ... with its ``parameter``. ``reference``: the
    value is 10 log₁₀ of the ratio to it with ``decibels``, else the ratio; None: the plain value."""

    needs: frozenset[str] = frozenset()

    def __init__(self, sound: SoundingFrame, what: str, reference: float | None = None, decibels: bool = True,
                 band: tuple[float, float] | None = None, kind: str = "mean", parameter: float | None = None,
                 sign: float = 1.0, name: str | None = None) -> None:
        self.sound, self.what, self.column = sound, what, sound.number(what)
        f = sound.frequencies
        lo, hi = (float(f[0]), float(f[-1])) if band is None else (float(v) for v in band)
        self.rows = np.flatnonzero((f >= lo * (1.0 - 1e-12)) & (f <= hi * (1.0 + 1e-12)))
        if not len(self.rows):
            raise ValueError(f"no frequency of the list lies between {lo:g} and {hi:g}")
        if reference is None and decibels:
            decibels = False
        if reference is not None and not reference > 0.0:
            raise ValueError("reference > 0 is required")
        self.reference, self.decibels, self.sign = reference, bool(decibels), float(sign)
        self.kind, self.parameter = kind, parameter
        self.weights = _band_weights(f[self.rows])
        self.name = name or f"sound: {what}"
        quantity = "power" if not what.startswith(("pressure ", "velocity of ")) else (
            "force^2/length^4" if what.startswith("pressure ") else "length^2/time^2")
        top = kind == "max"
        self.meaning = Meaning("1" if reference is not None else quantity, "kinks" if top else "smooth",
                               "where another frequency has the maximum" if top else "",
                               ("linear_vibration", "sound_is_small", "fluid_at_rest"))

    @classmethod
    def transmission(cls, sound: SoundingFrame, out: str, coming: float, **options: Any) -> BandSound:
        """Minus the transmission loss of a band in decibels: 10 log₁₀ of the mean power that leaves by ``out`` over the
        power ``coming`` with the wave. A loss of at least T is the constraint ``upper=-T``."""
        return cls(sound, out, coming, True, sign=-1.0, **{"name": "minus the transmission loss"} | options)

    def of(self, values: torch.Tensor, weights: np.ndarray | None = None) -> torch.Tensor:
        """The value from those at the frequencies of the band (``weights``: of other frequencies)."""
        v = self.sign * values
        if self.kind == "mean":
            r = (torch.from_numpy(self.weights if weights is None else weights) * v).sum()
        else:
            r = aggregate(v, self.kind, self.parameter)
        if self.reference is not None:
            r = r / self.reference
        if not self.decibels:
            return r
        if not bool(r > 0.0):
            raise ValueError(f"{self.name}: {float(r.detach()):.3g} has no level; the sign of {self.what!r} says which "
                             "way the power goes (> 0 what comes in)")
        return 10.0 * torch.log10(r)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        return self.of(self.sound.table(ctx)[torch.from_numpy(self.rows), self.column])


def _band_weights(f: np.ndarray) -> np.ndarray:
    """Weights of the trapezoidal mean over ascending frequencies, 1 together."""
    if len(f) == 1:
        return np.ones(1)
    d = np.diff(f)
    w = 0.5 * (np.concatenate([d, [0.0]]) + np.concatenate([[0.0], d]))
    return np.asarray(w / w.sum())


@dataclass(frozen=True, eq=False)
class BetweenFrequencies:
    """A response of one design on its own list and on a finer one: ``frequencies`` and ``values`` (before the mean and
    the decibels, with the sign of the response) of the finer list; ``listed`` and ``finer``: the response on both;
    ``largest``: the largest value and its frequency, ``largest_listed`` the same on the own list."""

    frequencies: np.ndarray
    values: np.ndarray
    listed: float
    finer: float
    largest: tuple[float, float]
    largest_listed: tuple[float, float]

    @property
    def missed(self) -> float:
        """Largest value over the largest listed one, in decibels."""
        return float(10.0 * math.log10(self.largest[0] / self.largest_listed[0]))


def between_frequencies(response: BandSound, p: Any, more: int = 8) -> BetweenFrequencies:
    """The band of ``response`` for the sizes ``p`` with ``more`` steps in place of every one (module notes)."""
    if more < 2 or len(response.rows) < 2:
        raise ValueError("more >= 2 and at least two frequencies in the band are required")
    f = response.sound.frequencies[response.rows]
    fine = np.concatenate([np.linspace(a, b, more, endpoint=False) for a, b in zip(f, f[1:], strict=False)] + [f[-1:]])
    raw = response.sound.at(fine.tolist()).values(p)[:, response.column]
    v = response.sign * raw
    own = v[::more]
    k, m = int(v.argmax()), int(own.argmax())
    listed, finer = (float(response.of(torch.from_numpy(q.copy()), w)) for q, w in (
        (raw[::more], None), (raw, _band_weights(fine))))
    return BetweenFrequencies(fine, v, listed, finer, (float(v[k]), float(fine[k])), (float(own[m]), float(f[m])))
