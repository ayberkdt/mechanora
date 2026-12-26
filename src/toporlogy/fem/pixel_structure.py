"""Natural frequencies of a finite part made of pixels, bounded from both sides for the part, not for a mesh of it.

The counting theorem of :mod:`toporlogy.fem.pixel_medium` knows nothing of periodicity: where a form Z on the moments of
each pixel lies below a(u, u) − sb(u, u) for all motions that the supports allow, the part has at most as many natural
frequencies below √s as ΣZ has negative eigenvalues. Conforming elements give the other side: the part has at least as
many as their pencil. Two counts are therefore enough for a statement about a band of frequencies ::

    #{ω_j < a} ≥ n₋(K_c − a²M_c),      #{ω_j < b} ≤ n₋(K_b − b²M_b):
    if both numbers are the same, no natural frequency of the part lies in [a, b)

(:meth:`PixelStructure.clear`). This is what a requirement "no resonance between a and b" asks for; that the mesh of a
design has none says little when the pixels are coarse, and stiff pixels that touch at a corner only are not joined.

**Supports** hold all components of the motion on sides of the box: the moments of these sides, or the nodes on them,
are taken out of the element matrices.

**Limits** as for the medium: linear, without damping, pixels of constant material, exact arithmetic up to the bound of
the rounding error of the counts, which has to be small against the distance to the next frequency.
"""
from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.fem.pixel_medium import PixelMedium, _conforming_element, _numbers
from toporlogy.solvers.phase_cover import PhaseFamily

__all__ = ["BandCheck", "PixelStructure"]


@dataclass(frozen=True)
class BandCheck:
    """``low`` ≤ number of natural frequencies below ``band[0]``, number of those below ``band[1]`` ≤ ``high``."""

    band: tuple[float, float]
    low: int
    high: int

    @property
    def clear(self) -> bool:
        """No natural frequency of the part in the band, proven."""
        return self.low == self.high


class PixelStructure:
    """``E``, ``rho``, ``law``, ``which`` as for :class:`~toporlogy.fem.pixel_medium.PixelMedium`; ``size`` (d,):
    lengths of the box; ``held``: supported sides of the box, (axis, end 0 or 1) or (axis, end, mask) with one entry for
    every pixel of that side."""

    def __init__(self, E: Any, rho: Any, law: Any, size: Any, held: Sequence[tuple[Any, ...]],
                 which: Any = None) -> None:
        size = np.asarray(size, float)
        if size.shape != (np.ndim(E),) or not (size > 0.0).all():
            raise ValueError("size: a positive length for every axis")
        self.medium = m = PixelMedium(E, rho, law, np.diag(size), which)
        m._corner = np.zeros((m.dim, len(m._on), *(2,) * m.dim))                                   # no phases, no gauge
        n = np.array(m.E.shape)
        pixels = m._pixels()
        self._held = np.zeros((len(pixels), 2 * m.dim), bool)                             # sides (axis, end) of a pixel
        for side in held:
            axis, end = int(side[0]), int(side[1])
            if not (0 <= axis < m.dim and end in (0, 1)):
                raise ValueError("held: (axis, end) with an axis of the box and end 0 or 1")
            face = tuple(int(v) for v in np.delete(n, axis))
            mask = np.ones(face, bool) if len(side) < 3 else np.asarray(side[2], bool)
            if mask.shape != face:
                raise ValueError(f"held: the mask of this side has the shape {face}")
            there = pixels[:, axis] == end * (n[axis] - 1)
            self._held[there, 2 * axis + end] |= mask[tuple(np.delete(pixels[there], axis, axis=1).T)]
        self._families: dict[tuple[str, float], PhaseFamily] = {}
        self._gone: dict[int, np.ndarray] = {}                                       # unknowns that are held, by pencil

    # ------------------------------------------------------------------------------------------------ pencils
    def _family(self, K: np.ndarray, M: np.ndarray, dofs: np.ndarray, off: np.ndarray) -> PhaseFamily:
        """Pencil with the unknowns ``off`` (pixels, nl) taken out: they keep a stiffness of their own and no mass."""
        rows = np.unique(np.column_stack([self.medium._kind, off]), axis=0, return_inverse=True)
        kinds, kind = rows[0], np.asarray(rows[1]).ravel()
        Ks, Ms = K[kinds[:, 0]].copy(), M[kinds[:, 0]].copy()
        for i, gone in enumerate(kinds[:, 1:].astype(bool)):
            Ks[i][gone], Ms[i][gone] = 0.0, 0.0
            Ks[i][:, gone], Ms[i][:, gone] = 0.0, 0.0
            Ks[i][gone, gone] = float(np.trace(K[kinds[i, 0]])) / K.shape[1]
        ne, nl = dofs.shape
        F = PhaseFamily(Ks, Ms, kind, dofs, np.zeros((ne, nl, 1)), np.zeros((1, 1, nl, nl)),
                        np.zeros((int(dofs.max()) + 1, 1)))
        self._gone[id(F)] = off
        return F

    def bounding(self, limit: float) -> PhaseFamily:
        """The pencil whose eigenvalues up to ``limit`` (a square of a frequency) are not above those of the part."""
        key = ("bounding", float(limit))
        if key not in self._families:
            m = self.medium
            F = m.bounding(limit)
            inner, side = (m.dim + 1) * m.ncomp, m.dim * m.ncomp
            dofs, _ = _numbers(m.E.shape, inner, side, False)
            off = np.hstack([np.zeros((len(m._on), inner), bool), np.repeat(self._held, side, axis=1)])
            self._families[key] = self._family(F.K, F.M, dofs[m._on], off)
        return self._families[key]

    def conforming(self, degree: int = 2) -> PhaseFamily:
        """The pencil of conforming elements: its eigenvalues are not below those of the part."""
        key = ("conforming", float(degree))
        if key not in self._families:
            m = self.medium
            F, nt, n = m.conforming(degree), m.ncomp, np.array(m.E.shape) * degree + 1
            local = np.rint((_conforming_element(m.laws[0], m.sides, degree)[2] + 0.5) * degree).astype(np.int64)
            at = m._pixels()[:, None] * degree + local
            number = np.ravel_multi_index(tuple(np.moveaxis(at, 2, 0)), tuple(n))
            gone = np.zeros(int(np.prod(n)), bool)                                  # a node on a held side of any pixel
            for a, end in itertools.product(range(m.dim), (0, 1)):
                on = local[:, a] == end * degree
                gone[number[self._held[:, 2 * a + end]][:, on]] = True
            dofs = (number[:, :, None] * nt + np.arange(nt)).reshape(len(at), -1)
            self._families[key] = self._family(F.K, F.M, dofs, np.repeat(gone[number], nt, axis=1))
        return self._families[key]

    # ------------------------------------------------------------------------------------------------ results
    def frequencies(self, n: int = 6) -> tuple[np.ndarray, np.ndarray]:
        """(n,), (n,): bounds of the ``n`` lowest circular frequencies of the part, from below and from above."""
        up = self.conforming().lowest([0.0], n, 1.0, tol=1e-6).lam
        limit = 1.001 * float(up[-1])
        w = math.sqrt(max(limit, 1e-300))
        up = self.conforming().lowest([0.0], n, w, tol=1e-6).lam
        low = np.minimum(self.bounding(limit).counted([0.0], n, w), limit)
        return np.sqrt(low), np.sqrt(np.maximum(up, 0.0))

    def clear(self, a: float, b: float) -> BandCheck:
        """How many natural frequencies lie below ``a`` at least and below ``b`` at most (module notes)."""
        if not 0.0 < a < b:
            raise ValueError("0 < a < b is required")
        low = self.conforming().negative([0.0], (a * (1.0 - 1e-9)) ** 2)
        s = (b * (1.0 + 1e-9)) ** 2
        return BandCheck((float(a), float(b)), low, self.bounding(s).negative([0.0], s))
