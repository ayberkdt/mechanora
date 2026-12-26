"""Design of the cell of a periodic structure for a gap between two bands of waves, as a Study response.

The whole box of the study is the cell (:mod:`toporlogy.fem.bloch`); no state of the study is needed. With ω_j(φ) the
waves of the present design at a few phases φ, ::

    a = (Σ_{φ, j ≤ n} ω_j(φ)^p)^{1/p},     b = (Σ_{φ, n < j ≤ n + m} ω_j(φ)^{−p})^{−1/p},     value = 2(b − a)/(b + a).

a is not below the largest frequency of the lower bands at these phases and b not above the smallest of the upper ones,
so that the value is not larger than the gap between them; it is a smooth function of the design also where bands meet,
because it does not know their order within the two groups. The unit of the frequency drops out.

**Which phases.** The walk along the edges of the irreducible zone (``edges``) is the usual choice. The extrema of the
bands lie there often, not always, and nothing keeps a design from closing its gap where nobody looks. By Danskin's
theorem the derivative of the smallest ω_{n+1} over all φ is that at the φ where it is taken; so ``critical`` phases do
better: each design is looked at on a grid over half of the zone, the best local extrema of ω_n and ω_{n+1} are followed
to their tops with their slopes, and the sums above run over these (:class:`CriticalPhases`).

**Which waves.** Those of the elements of the study lie above the waves of the medium. A design may live on this error,
most of all where stiff pixels touch at a corner. With ``bounds`` a is taken from conforming elements of second degree
and b from the pencil that bounds the medium from below (:mod:`toporlogy.fem.pixel_medium`): the value is then not
larger than the gap **of the medium** at these phases, whatever the mesh. The bound is of the kind that the proof at the
end uses, so that nothing is left to discover there but phases that the search missed.

What a finished design has for all waves is answered with a proof by :meth:`~toporlogy.fem.pixel_medium.PixelMedium.gap`
for the medium and by :meth:`~toporlogy.fem.bloch.PeriodicCell.gap` for its mesh.

**Start.** A uniform cell has no gap and, by symmetry, no derivative that leads to one: begin with something in the
middle. **Two solids** need the ratio of their densities (``density_ratio``) and moduli (the interpolation of the
study). **Holes**: the waves of the void have to lie above the bands that matter. With ``density_ratio`` equal to
``emin_ratio`` they are as fast as in the solid, which is enough for holes smaller than the wavelength; a smaller ratio
is safer and makes the proof longer.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import scipy.optimize as sopt
import torch

from toporlogy.core.domain import require_grid
from toporlogy.fem.bloch import Bands, PeriodicCell
from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.pixel_medium import PixelMedium
from toporlogy.optimization.responses import EvalContext, Response
from toporlogy.references import cite
from toporlogy.solvers.phase_cover import PhaseWaves

__all__ = ["CriticalPhases", "RelativeBandGap", "edges"]


def edges(dim: int, per: int = 4) -> np.ndarray:
    """Phases (q, dim) along the edges of the irreducible zone of a square (Γ X M Γ) or cubic lattice (Γ X M R Γ and
    X R), ``per`` steps an edge; Γ itself is left out of the repeated corners."""
    c = np.pi * np.array([[0, 0], [1, 0], [1, 1], [0, 0]] if dim == 2 else
                         [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1], [0, 0, 0]], float)
    pts = [a + (b - a) * t for a, b in zip(c[:-1], c[1:], strict=True) for t in np.arange(per) / per]
    if dim == 3:
        pts += [np.pi * np.array([1.0, t, t]) for t in np.arange(1, per) / per]
    return np.stack(pts)


class CriticalPhases:
    """Phases where band ``n`` is highest and the next one lowest, for one design after the other. ``steps``: grid
    over a period, used for half of the zone (ω(−φ) = ω(φ)); ``most``: local extrema followed on each side of the gap;
    ``window``: how far below the best of the grid, relative to its frequency, they may lie."""

    def __init__(self, m: int, n: int, steps: int = 8, most: int = 4, window: float = 0.05) -> None:
        if m < 1 or n < 1 or steps < 2 or most < 1 or not window > 0.0:
            raise ValueError("m, n, most >= 1, steps >= 2 and window > 0 are required")
        self.n, self.steps, self.most, self.window = int(n), int(steps), int(most), float(window)
        grid = np.stack(np.meshgrid(*[np.arange(steps)] * m, indexing="ij"), -1).reshape(-1, m)
        mirror = np.ravel_multi_index(tuple((-grid % steps).T), (steps,) * m)
        self._half = np.flatnonzero(np.arange(len(grid)) <= mirror)
        self._full = np.minimum(np.arange(len(grid)), mirror)
        self.grid = np.asarray((2.0 * grid / steps + 1.0) % 2.0 - 1.0) * np.pi
        around = np.vstack([np.eye(m, dtype=np.int64), -np.eye(m, dtype=np.int64)])        # along the axes only: ridges
        self._near = np.ravel_multi_index(tuple(np.moveaxis((grid[:, None] + around) % steps, 2, 0)), (steps,) * m)
        self.last: dict[int, Bands] = {}
        self.solves = 0

    def __call__(self, cell: PeriodicCell) -> np.ndarray:
        """(q, m): the phases, each only once."""
        n = self.n
        for i in self._half:
            self.last[int(i)] = cell.bands(self.grid[i], n + 1, self.last.get(int(i)))
        self.solves += len(self._half)
        w = np.stack([self.last[int(i)].omega[n - 1:n + 1] for i in self._full])
        out: list[np.ndarray] = []
        for j, sign in ((0, -1.0), (1, 1.0)):
            v = sign * w[:, j]                                                                            # to be lowest
            low = np.flatnonzero((v <= v[self._near].min(axis=1)) & (v <= v.min() + self.window * abs(v.min())))
            low = np.unique(self._full[low])
            for i in low[np.argsort(v[low], kind="stable")][:self.most]:
                p = self._followed(cell, int(i), n - 1 + j, sign)
                near = [(s * p - q + np.pi) % (2.0 * np.pi) - np.pi for q in out for s in (1.0, -1.0)]
                if all(np.abs(d).max() > 0.02 for d in near):
                    out.append(p)
        return np.stack(out)

    def _followed(self, cell: PeriodicCell, i: int, band: int, sign: float) -> np.ndarray:
        """From a point of the grid to the extremum of its band next to it, by its slopes."""
        start, reach = self.grid[i], 2.0 * np.pi / self.steps
        near = self.last[i]

        def value(p: np.ndarray) -> tuple[float, np.ndarray]:
            self.solves += 1
            f = cell.bands(p, self.n + 1, near)
            w = float(f.omega[band])
            if not w > 0.0:
                return 0.0, np.zeros(len(p))
            group = next(g for g in f.groups if band in g)
            # where bands meet, the slope of the one that goes on being the lowest (highest)
            at = band - group[0] if sign > 0.0 else len(group) - 1 - (band - group[0])
            G = [cell.phase_slopes(f, group, k) for k in range(len(p))]
            if len(group) == 1:
                g = np.array([float(a[0, 0].real) for a in G])
            else:
                mix = np.random.default_rng(0).standard_normal(len(G))
                U = np.linalg.eigh(sum(r * a for r, a in zip(mix, G, strict=True)))[1]
                g = np.array([float((U[:, at].conj() @ a @ U[:, at]).real) for a in G])
            return sign * w, sign * g / (2.0 * w)
        r = sopt.minimize(value, start, jac=True, method="L-BFGS-B", bounds=[(v - reach, v + reach) for v in start],
                          options={"maxiter": 8, "maxfun": 12, "ftol": 1e-9})
        return np.asarray(r.x if r.fun <= sign * near.omega[band] else start, float)


class _Bands(torch.autograd.Function):
    """(E, ρ) of the elements → ω (phases, bands)."""

    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, rho: torch.Tensor, owner: Any) -> torch.Tensor:
        cell = owner.cell.with_fields(*(v.detach().cpu().double().numpy() for v in (E, rho)))
        found = [cell.bands(p, owner.total, owner.last[i]) for i, p in enumerate(owner.phases)]
        owner.last = found
        ctx.cell, ctx.found, ctx.total = cell, found, owner.total
        ctx.kind = E.dtype, E.device
        return torch.as_tensor(np.stack([f.omega[:owner.total] for f in found]), dtype=E.dtype, device=E.device)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> Any:
        G, cell = g.detach().cpu().double().numpy(), ctx.cell
        dE, dr = np.zeros(len(cell.cells)), np.zeros(len(cell.cells))
        for f, row in zip(ctx.found, G, strict=True):
            w = f.omega[:ctx.total]
            k, m = cell.energies(f, np.where(w > 0.0, row / np.where(w > 0.0, 2.0 * w, 1.0), 0.0))
            dE, dr = dE + k, dr - m
        dtype, device = ctx.kind
        return *(torch.as_tensor(v, dtype=dtype, device=device) for v in (dE, dr)), None


class _BoundedBands(torch.autograd.Function):
    """(E, ρ) of the pixels → ω (phases, bands): the first n from above, the others from below."""

    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, rho: torch.Tensor, owner: Any) -> torch.Tensor:
        shape = owner.medium.E.shape
        medium = owner.medium.with_fields(*(v.detach().cpu().double().numpy().reshape(shape) for v in (E, rho)))
        n, total, found, rows = owner.n, owner.total, [], []
        for i, p in enumerate(owner.phases):
            a, b = owner.near[i]
            w = 1.0 if a is None else math.sqrt(max(float(a.lam[n - 1]), 1e-300))
            a = medium.conforming().lowest(p, total, w, a, 1e-6)
            if not float(a.lam[-1]) < 0.9 * owner.limit:                 # moves seldom, so that the value stays smooth
                owner.limit = 2.0 * float(a.lam[-1])
            b = medium.bounding(owner.limit).lowest(p, total, math.sqrt(float(a.lam[n])), b, 1e-6)
            found.append((a, b, owner.limit))
            rows.append(np.r_[a.lam[:n], b.lam[n:]])
        owner.near = [(a, b) for a, b, _ in found]
        ctx.medium, ctx.found, ctx.n, ctx.kind = medium, found, n, (E.dtype, E.device, E.shape)
        return torch.as_tensor(np.sqrt(np.maximum(np.stack(rows), 0.0)), dtype=E.dtype, device=E.device)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> Any:
        G, medium, n = g.detach().cpu().double().numpy(), ctx.medium, ctx.n
        out = np.zeros((2, *medium.E.shape))
        for (a, b, limit), row in zip(ctx.found, G, strict=True):
            for W, cut, on in ((a, None, slice(0, n)), (b, limit, slice(n, len(row)))):
                c, w = np.zeros(len(row)), np.sqrt(np.maximum(W.lam, 0.0))
                c[on] = np.where(w[on] > 0.0, row[on] / np.where(w[on] > 0.0, 2.0 * w[on], 1.0), 0.0)
                out += np.stack(medium.slopes(W, c, cut))
        dtype, device, shape = ctx.kind
        return *(torch.as_tensor(v.reshape(shape), dtype=dtype, device=device) for v in out), None


class RelativeBandGap(Response):
    """Lower bound of the relative gap between band ``n`` and the next at the ``phases`` (module notes), to be
    maximised. ``phases``: (q, m), "critical" or None for :func:`edges`; ``density``: module x̄ → ρ on the element
    grid; ``upper``: bands above the gap that take part; ``p``: exponent; ``D``: elasticity of modulus one;
    ``bounds``: waves of the medium, bounded from both sides, instead of those of the mesh; ``steps``: grid of the
    critical phases."""

    needs: frozenset[str] = frozenset()
    name = "band_gap"

    @cite("sigmund_jensen_2003", note="the aim; the smooth form is another one")
    def __init__(self, domain: Any, n: int, density: Any, nu: float = 0.3, phases: Any = None, upper: int = 3,
                 p: float = 100.0, D: np.ndarray | None = None, bounds: bool = False, steps: int = 8) -> None:
        require_grid(domain, "RelativeBandGap")
        if n < 1 or upper < 1 or not p >= 1.0:
            raise ValueError("n >= 1, upper >= 1 and p >= 1 are required")
        self.n, self.total, self.p, self.density = int(n), int(n) + int(upper), float(p), density
        ones = np.ones(domain.n_active)
        self.cell = PeriodicCell.from_grid(domain, ones, ones, nu, D)
        m = len(self.cell.lattice)
        if isinstance(phases, str) and phases != "critical":
            raise ValueError('phases: "critical", an array or None')
        self.critical = CriticalPhases(m, self.n, steps) if isinstance(phases, str) else None
        self.phases = edges(domain.dim) if phases is None or self.critical else np.atleast_2d(np.asarray(phases, float))
        if self.phases.shape[1] != m:
            raise ValueError(f"a phase has {m} components")
        self.last: list[Bands | None] = [None] * len(self.phases)
        self.medium: PixelMedium | None = None
        if bounds:
            if domain.n_active != int(np.prod(domain.shape)):
                raise ValueError("bounds: the whole box has to take part in the design")
            law = (D_iso(nu) if domain.dim == 3 else D_plane_stress(nu)) if D is None else np.asarray(D, float)
            size = np.array(domain.shape) * domain.h
            self.medium = PixelMedium(np.ones(domain.shape), np.ones(domain.shape), law, np.diag(size))
        self.near: list[tuple[PhaseWaves | None, PhaseWaves | None]] = [(None, None)] * len(self.phases)
        self.limit = 0.0

    def _move(self, E: torch.Tensor, rho: torch.Tensor) -> None:
        """The critical phases of the present design, with the waves met nearest to them as a start."""
        assert self.critical is not None
        cell = self.cell.with_fields(*(v.detach().cpu().double().numpy() for v in (E, rho)))
        old, self.phases = self.phases, self.critical(cell)
        i = np.abs(self.phases[:, None] - old[None]).max(axis=2).argmin(axis=1)
        self.last, self.near = [self.last[k] for k in i], [self.near[k] for k in i]

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        act = torch.as_tensor(ctx.domain.active_elements, dtype=torch.long, device=ctx.E.device)
        E, rho = ctx.E.reshape(-1)[act], self.density(ctx.xphys).reshape(-1)[act]
        if self.critical is not None:
            self._move(E, rho)
        w = (_Bands if self.medium is None else _BoundedBands).apply(E, rho, self)
        low, high = w[:, :self.n], w[:, self.n:]
        a, b = low.detach().max(), high.detach().min()                                      # no overflow; they drop out
        top = a * ((low / a) ** self.p).sum() ** (1.0 / self.p)
        bottom = b * ((b / high) ** self.p).sum() ** (-1.0 / self.p)
        out: torch.Tensor = 2.0 * (bottom - top) / (bottom + top)
        return out
