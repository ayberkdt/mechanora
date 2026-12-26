"""The response of a part made of pixels to a harmonic load, bounded for the part, not for a mesh of it.

The work G(s) = f(u) of a load on the motion that it causes, without damping, a(u, v) − s b(u, v) = f(v), s = ω², is
enclosed by two solutions as long as the counts of :mod:`toporlogy.fem.pixel_structure` agree on the number of natural
frequencies below ω (:func:`part_response`) ::

    f_cᵀ(K_c − sM_c)⁻¹f_c ≤ G(s) ≤ f_bᵀ(K_b − sM_b)⁻¹f_b.

*Why.* a − sb − f(·)²/g has one negative direction more than a − sb if g > 0 and G > g, one less if g < 0 and G < g, and
the same number otherwise. The load is a combination of the moments of the pixels, so that the term can be added to the
form on the moments, which stays below; conforming elements count from the other side. If the bound were wrong, a g
between the two values would contradict the counts. For s = 0 these are the principles of the least potential and
complementary energy; above the first natural frequency neither is a minimum any more, and the bounds still hold.

**A whole band, with damping** (:func:`part_peak`). With the natural frequencies λ_j and the work f_j of the load on the
modes, G(s) = Σ_j(f_j²/λ_j)/(1 − s/λ_j), and with a loss factor η or a damping ratio ζ that all modes share ::

    H(ω) = Σ_j (f_j²/λ_j) h(1/λ_j; s),        h(t; s) = 1/(1 + iη − st)   or   1/(1 − st + 2iζ√(st)).

The weights are not known; known is that they are not negative, where the λ_j lie (two-sided bounds, and everything
above the last one computed), and G at a few points beside the resonances. What an integral over such a spectrum can be
at most is a linear programme with a certificate (:mod:`toporlogy.solvers.moment_bounds`). For a piece of the band it is
asked for the largest |h|, and for the largest Re(e^{iθ}h) in 16 directions θ, which puts H(ω) for all ω of the piece in
a polygon. Pieces are halved until the farthest point of all polygons is close to what is certainly reached. Nothing is
left out: not the modes above the last one, not the frequencies between samples, not the error of the mesh.

**From below**: a polygon that does not contain 0 keeps |H| above its distance; and some mode of a group of p in the
band has at least 1/p of its weight, and at its own frequency |H| ≥ |Im H| ≥ (weight)/η, as all terms of Im H have one
sign.

**Another place.** The work of a second load p on the motion has the weights f_jp_j/λ_j of both signs. It is the
difference of two responses, 4τH_fp = H_{f+τp} − H_{f−τp}, and |H_fp|² ≤ (Σ_j f_j²|h_j|/λ_j)(Σ_j p_j²|h_j|/λ_j).

**A moving base** is the load −ρ·(its acceleration); the acceleration at a place is that of the base minus ω²H, a
polygon moved by a number.

**Scatter of the modulus** as in :func:`~toporlogy.fem.resonance.scattered_peak`.

**Limits.** Forces constant in a pixel or on a side of the box; damping the same for all modes; what is bounded is the
work of a load: for a unit force spread over a patch the mean motion of the patch in its direction (the motion under a
point force on a continuum is infinite).
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.domain import Domain
from toporlogy.fem.pixel_structure import PixelStructure, box_sides
from toporlogy.fem.resonance import ORDERS, over_scatter
from toporlogy.solvers.moment_bounds import MomentBounds
from toporlogy.solvers.phase_cover import PhaseFamily

__all__ = ["PartPeak", "PixelLoad", "part_peak", "part_response"]

ROOM = 1e-9                                                                    #: relative room for rounding errors


@dataclass(frozen=True)
class PixelLoad:
    """Forces on a part. ``sides``: (axis, end 0 or 1, traction (components,)) or (axis, end, traction, mask), the mask
    with one entry for every pixel of that side of the box; without it all of the material there is loaded. ``body``
    (components,) or (n₁, …, n_d, components): force per volume, constant in a pixel; ``base`` (components,):
    acceleration of the supports, the load −ρ·base; the response is then relative to the supports."""

    sides: Sequence[tuple[Any, ...]] = ()
    body: Any = None
    base: Any = None

    @classmethod
    def patch(cls, domain: Domain, solid: Any, nodes: Any, force: Any) -> PixelLoad:
        """The total ``force`` (d,) spread evenly over the pixel sides on the box with all nodes among ``nodes``."""
        on = np.asarray(solid, bool).reshape(domain.shape) & domain.active
        sides = box_sides(domain, on, nodes)
        count = sum(int(m.sum()) for _, _, m in sides)
        if not count:
            raise ValueError("no side of a solid pixel on the box has all its nodes in the patch")
        t = np.asarray(force, float) / (count * domain.h ** (domain.dim - 1))
        return cls(sides=[(a, e, t, m) for a, e, m in sides])

    def _total(self, part: PixelStructure) -> np.ndarray:
        """(components,): sum of the forces, from the moments of degree zero."""
        F, m = part.bounding(1e-12), part.medium
        f, nt = self._entries(part, F, 0, True), m.ncomp
        first = [0, *((m.dim + 1) * nt + k * m.dim * nt for k in range(2 * m.dim))]                # of degree zero
        rows = [f[:, a:a + nt] for a in first]
        return np.asarray(sum(v.sum(axis=0) for v in rows))

    def _entries(self, part: PixelStructure, F: PhaseFamily, degree: int, each: bool = False) -> np.ndarray:
        """(unknowns,): the load on the moments (``degree`` 0) or on the nodes of conforming elements; ``each``: pixel
        by pixel, with what goes into the supports."""
        m, off = part.medium, part._gone[id(F)]
        n, nt, pixels, on = np.array(m.E.shape), m.ncomp, m._pixels(), len(m._on)
        sides = np.linalg.norm(m.sides, axis=1)
        volume, out = float(np.prod(sides)), np.zeros((on, off.shape[1]))
        b = np.zeros((on, nt))
        if self.body is not None:
            v = np.asarray(self.body, float)
            if v.shape not in ((nt,), (*m.E.shape, nt)):
                raise ValueError(f"body: ({nt},) or an entry for every pixel")
            b += v if v.ndim == 1 else v.reshape(-1, nt)[m._on]
        if self.base is not None:
            b -= m.rho.ravel()[m._on][:, None] * np.asarray(self.base, float).reshape(nt)
        mean = _means(m.dim, degree) if degree else None
        out += volume * (np.pad(b, ((0, 0), (0, off.shape[1] - nt))) if mean is None
                         else (mean[None, :, None] * b[:, None, :]).reshape(on, -1))
        for side in self.sides:
            axis, end, t = int(side[0]), int(side[1]), np.asarray(side[2], float).reshape(nt)
            face = tuple(int(v) for v in np.delete(n, axis))
            mask = np.ones(face, bool) if len(side) < 4 else np.asarray(side[3], bool)
            if mask.shape != face:
                raise ValueError(f"sides: the mask of this side has the shape {face}")
            there = np.flatnonzero(pixels[:, axis] == end * (n[axis] - 1))
            hit = there[mask[tuple(np.delete(pixels[there], axis, axis=1).T)]]
            if not len(hit) or (len(side) > 3 and len(hit) < mask.sum()):
                raise ValueError("sides: a load on a side without material")
            area = volume / sides[axis]
            if mean is None:
                first = (m.dim + 1) * nt + (2 * axis + end) * m.dim * nt
                out[np.ix_(hit, np.arange(first, first + nt))] += area * t
            else:
                out[hit] += area * (_means(m.dim, degree, axis, end)[:, None] * t).ravel()
        if each:
            return out
        out[off] = 0.0
        return np.asarray(F._gather @ out.ravel())


def _means(dim: int, degree: int, axis: int = -1, end: int = 0) -> np.ndarray:
    """(nodes,): the mean of a field over an element, or over one side of it, from its values at the nodes."""
    x = np.linspace(0.0, 1.0, degree + 1)
    w = np.linalg.solve(np.vander(x, increasing=True).T, 1.0 / np.arange(1, degree + 2))
    out = np.ones(1)
    for a in range(dim):
        out = np.kron(out, np.eye(degree + 1)[end * degree] if a == axis else w)
    return out


def _work(F: PhaseFamily, f: np.ndarray, s: float) -> tuple[np.ndarray, int]:
    """(loads, loads): fᵀ(K − sM)⁻¹f, with the first correction for the error of the solution; and the number of
    eigenvalues below s."""
    t = np.ones(F.dofs.shape, complex)
    data = F._entries(True, t) - s * F._entries(False, t)
    lu = F._lu(data)
    X = F._solve(lu, f).real
    F.solves += 1
    return (np.asarray(f.T @ X + X.T @ (f - np.asarray(F._csr(data).real @ X))),
            int(np.count_nonzero(np.asarray(lu.U.diagonal()).real < 0.0)))


def _enclosed(part: PixelStructure, loads: Sequence[PixelLoad], limit: float) -> Callable[[float], np.ndarray]:
    """s ↦ (2, loads, loads): the matrices of the work from the two pencils; for every combination c of the loads
    cᵀGc lies between them. Refused where they count another number of natural frequencies below s."""
    up, low = part.conforming(), part.bounding(limit)
    fc, fb = (np.stack([v._entries(part, F, d) for v in loads], axis=1) for F, d in ((up, 2), (low, 0)))

    def at(s: float) -> np.ndarray:
        (a, few), (b, many) = _work(up, fc, s), _work(low, fb, s)
        if few != many:
            raise ValueError(f"at least {few} and at most {many} natural frequencies lie below {math.sqrt(s):.6g}: "
                             "smaller pixels are needed to tell on which side of a resonance it is")
        return np.stack([a, b])
    return at


def _bounds(W: np.ndarray, c: np.ndarray) -> np.ndarray:
    """(2,): cᵀWc of both pencils with room for rounding errors."""
    a, b = (float(c @ w @ c) for w in W)
    return np.array([a - ROOM * abs(a), b + ROOM * abs(b)])


def part_response(part: PixelStructure, load: PixelLoad, omega: float) -> tuple[float, float]:
    """Bounds of the work of the load on the motion that it causes at the circular frequency ``omega``, without damping
    (module notes). At 0 the static compliance of the part lies between them."""
    if not omega >= 0.0:
        raise ValueError("omega >= 0 is required")
    s = float(omega) ** 2
    if s == 0.0 and not part.frequencies(1)[0][0] > 0.0:
        raise ValueError("the part, or a piece of it, is not held")
    out = _bounds(_enclosed(part, [load], max(s, 1e-12))(s), np.ones(1))
    return float(out[0]), float(out[1])


@dataclass(frozen=True)
class PartPeak:
    """The largest response of a part in a band lies between ``lower`` and ``upper``; ``piece``: the piece of the band,
    two circular frequencies, that has the upper bound; ``frequencies`` (n, 2): bounds of the natural frequencies used,
    the last one only from below; ``points``: frequencies at which the two pencils were solved; ``scale``: multiple of
    the modulus with the upper bound."""

    lower: float
    upper: float
    piece: tuple[float, float]
    frequencies: np.ndarray
    points: np.ndarray
    scale: float = 1.0


def part_peak(part: PixelStructure, load: PixelLoad, lo: float, hi: float, loss: float | None = None,
              ratio: float | None = None, kind: str = "displacement", place: PixelLoad | None = None,
              scatter: tuple[float, float] = (1.0, 1.0), rtol: float = 0.02, points: int = 4) -> PartPeak:
    """Bounds of the largest ωⁿ|H(ω)|, ``lo`` ≤ ω ≤ ``hi``, n = 0, 1, 2 for ``kind`` displacement, velocity,
    acceleration, H the work of ``load`` (or of ``place``) on the motion under ``load``, with a loss factor ``loss`` or
    a damping ``ratio`` of all modes, for all multiples of the modulus in ``scatter``. With a moving base and a
    ``place``, the acceleration is the absolute one, supports included. ``points``: solutions on each
    side of a resonance; the work stops when the bounds are within ``rtol`` or halving a piece gains nothing."""
    if kind not in ORDERS:
        raise ValueError(f"kind: one of {sorted(ORDERS)}")
    if not 0.0 < lo < hi:
        raise ValueError("0 < lo < hi is required")
    if (loss is None) == (ratio is None) or not 0.0 < (loss if loss is not None else ratio or 0.0) < (
            math.inf if ratio is None else 0.7):
        raise ValueError("a loss factor > 0 or a damping ratio between 0 and 0.7 is required")
    a, b = (float(v) for v in scatter)
    if not 0.0 < a <= 1.0 <= b:
        raise ValueError("scatter: two multiples of the modulus around 1, the smaller one first")
    h = _Damped(loss, ratio)
    known = _Known(part, [load] if place is None else [load, place], (lo / math.sqrt(b), hi / math.sqrt(a)), points)
    rest = 0.0
    if kind == "acceleration" and place is not None and load.base is not None:
        rest = float(place._total(part) @ np.asarray(load.base, float).ravel())
    found = over_scatter(lambda c, d, n: known.peak(h, c, d, n, rtol, rest), lo, hi, (a, b), ORDERS[kind])
    c, p, s = max(found, key=lambda v: v[0] * v[1].upper)
    s = min(max(s if math.isfinite(s) else lo * lo / (p.piece[0] * p.piece[1]), a), b)
    return PartPeak(max(v[0] * v[1].lower for v in found), c * p.upper, p.piece, p.frequencies, p.points, s)


class _Damped:
    """h(t; s) = (P(y) − iD(y))/q(y) with y = st, P = 1 − y, D = η or 2ζ√y and q = P² + D² = y² − 2cy + d."""

    def __init__(self, loss: float | None, ratio: float | None) -> None:
        self.eta, self.zeta = loss, ratio
        if loss is not None:
            self.c, self.d, self.at_resonance = 1.0, 1.0 + loss ** 2, 1.0 / loss                       # |Im h(1/s; s)|
        else:
            z = float(ratio or 0.0)
            self.c, self.d, self.at_resonance = 1.0 - 2.0 * z ** 2, 1.0, 0.5 / z

    def q(self, y: np.ndarray) -> np.ndarray:
        return np.asarray(y * y - 2.0 * self.c * y + self.d)

    def largest(self, t: np.ndarray, a: float, b: float, n: int) -> np.ndarray:
        """Largest sⁿᐟ²|h(t; s)| for a ≤ s ≤ b: at (n − 2)y² + 2(1 − n)cy + nd = 0 or at the nearer end."""
        top = (self.c, math.sqrt(self.d), self.d / self.c)[n]
        with np.errstate(divide="ignore"):
            s = np.clip(top / t, a, b)
        return np.asarray(s ** (0.5 * n) / np.sqrt(self.q(s * t)))

    def turned(self, t: np.ndarray, a: float, b: float, n: int, angle: float, y0: float) -> np.ndarray:
        """At least the largest sⁿᐟ² Re(e^{iθ}h(t; s)) for a ≤ s ≤ b, θ = ``angle``; y ≤ y₀ on this part."""
        A, B = self._line(angle, y0)
        with np.errstate(divide="ignore", invalid="ignore"):                               # B·y² + 2A·y = B·d + 2A·c
            root = np.sqrt(A * A + B * (B * self.d + 2.0 * A * self.c))
            at = [(-A + g * root) / B if abs(B) > 1e-12 else np.array(self.c) for g in (1.0, -1.0)]
        y = np.stack([a * t, b * t, *(np.clip(np.nan_to_num(v, nan=0.0), a * t, b * t) for v in at)])
        v = ((A + B * y) / self.q(y)).max(axis=0)
        return np.asarray(np.maximum(v * a ** (0.5 * n), v * b ** (0.5 * n)))

    def _line(self, angle: float, y0: float) -> tuple[float, float]:
        """A, B with P·cos θ + D·sin θ ≤ A + By for 0 ≤ y ≤ y₀, an equation for a loss factor. 2ζ√y lies below its
        tangent at y₀ and above its chord."""
        g, e = math.cos(angle), math.sin(angle)
        if self.eta is not None:
            return g + self.eta * e, -g
        z = float(self.zeta or 0.0) * math.sqrt(max(y0, 1e-300))
        return (g + z * e, -g + z * e / y0) if e > 0.0 else (g, -g + 2.0 * z * e / y0)

    def bend(self, t0: np.ndarray, t1: np.ndarray, a: float, b: float, n: int, line: tuple[float, float] | None = None
             ) -> np.ndarray:
        """What −∂²/∂t² of sⁿᐟ²q⁻¹ᐟ² or sⁿᐟ²(A + By)/q does not exceed for t₀ ≤ t ≤ t₁, a ≤ s ≤ b. √q changes by at
        most s|Δt|; |q′| ≤ 2√q, q″ = 2."""
        r = 1.0 / self.largest(0.5 * (t0 + t1), a, b, 0) - 0.5 * b * (t1 - t0)
        with np.errstate(divide="ignore"):
            i = np.where(r > 0.0, 1.0 / np.maximum(r, 1e-300), np.inf)
        if line is None:
            return np.asarray(b ** (2.0 + 0.5 * n) * i ** 3)
        N = np.maximum(np.abs(line[0] + line[1] * a * t0), np.abs(line[0] + line[1] * b * t1))
        return np.asarray(b ** (2.0 + 0.5 * n) * (4.0 * abs(line[1]) * i ** 3 + 10.0 * N * i ** 4))


class _Known:
    """What two pencils say about a part and its loads: where the squares of the natural frequencies are, and the work
    at points between them. ``terms``: the response as a sum of (factor, index of a combination of the loads)."""

    def __init__(self, part: PixelStructure, loads: Sequence[PixelLoad], band: tuple[float, float],
                 points: int) -> None:
        top = 2.0 * band[1] ** 2
        n = part.conforming().negative([0.0], top) + 1
        for _ in range(6):
            try:
                low, up = part.frequencies(n)
            except (ValueError, RuntimeError) as e:
                raise ValueError("the pixels are too large to bound the natural frequencies above the band") from e
            if low[-1] ** 2 >= top:
                break
            n += 1 + n // 8
        else:
            raise ValueError("the pixels are too large to bound the natural frequencies above the band")
        if not low[0] > 0.0:
            raise ValueError("the part, or a piece of it, is not held")
        self.frequencies = np.stack([low, np.r_[up[:-1], np.inf]], axis=1)
        l, u = low ** 2, np.r_[up[:-1] ** 2, np.inf]
        groups = [[float(l[0]), float(u[0]), 1]]
        for a, b in zip(l[1:], u[1:], strict=True):                              # frequencies that cannot be told apart
            last = groups[-1]
            if a - last[1] < max(0.5 * (last[1] - last[0]), 1e-6 * a):
                last[1], last[2] = max(last[1], float(b)), last[2] + 1
            else:
                groups.append([float(a), float(b), 1])
        self.groups = [(a, b, int(p)) for a, b, p in groups]
        if not math.isinf(self.groups[-1][1]) or self.groups[-1][0] < 1.2 * band[1] ** 2:
            raise ValueError("the pixels are too large to tell the natural frequencies of the band apart")
        x = {0.0}
        for (a, b, _), (c, d, _) in zip([(0.0, 0.0, 0), *self.groups[:-1]], self.groups, strict=True):
            near = d > 0.4 * band[0] ** 2 and b < 2.5 * band[1] ** 2
            gap, steps = c - b, np.geomspace(0.01, 0.4, points) if near else np.array([0.45])
            for wide, edge, way in ((b - a, b, 1.0), (min(d, 2.0 * c) - c, c, -1.0)):
                if edge > 0.0:
                    away = np.maximum(gap * steps, np.minimum(2.0 * wide * steps / steps[0], 0.45 * gap))
                    close = [v for v in (0.15 * wide, 0.6 * wide) if near and 1e-6 * edge < v < away[0]]
                    x |= set(edge + way * np.r_[close, away])
        self.x = np.array(sorted(float(v) for v in x))
        at = _enclosed(part, loads, float(low[-1]) ** 2 * 1.001)
        W = np.stack([at(float(s)) for s in self.x])
        if not np.einsum("kk->k", W[0, 0]).min() > 0.0:
            raise ValueError("a load that moves nothing")
        if len(loads) == 1:
            combine = [np.ones(1)]
            self.terms = [(1.0, 0)]
        else:
            tau = math.sqrt(W[0, 0, 0, 0] / W[0, 0, 1, 1])
            combine = [np.array(v) for v in ((1.0, 0.0), (0.0, 1.0), (1.0, tau), (1.0, -tau))]
            self.terms = [(0.25 / tau, 2), (-0.25 / tau, 3)]
        self.G = np.array([[_bounds(w, c) for w in W] for c in combine])                  # (combinations, points, 2)
        self.parts = [(0.0 if math.isinf(b) else 1.0 / b, 1.0 / a) for a, b, _ in self.groups]
        self.programme = MomentBounds(self.x, self.parts)

    def _integral(self, k: int, goal: Any, bend: Any) -> float:
        return self.programme.largest(self.G[k, :, 0], self.G[k, :, 1], goal, bend)[0]

    def above(self, h: _Damped, a: float, b: float, n: int) -> float:
        """Bound of sⁿᐟ²|H| for a ≤ s ≤ b from the largest |h|."""
        every = [max(self._integral(k, lambda i, t: h.largest(t, a, b, n), lambda i, p, q: h.bend(p, q, a, b, n)), 0.0)
                 for k in range(min(len(self.G), 2))]
        return math.sqrt(every[0] * every[-1])

    def polygon(self, h: _Damped, a: float, b: float, n: int, rest: float = 0.0) -> tuple[float, float]:
        """(least, largest) |x − rest| of a polygon that contains sⁿᐟ²H for a ≤ s ≤ b."""
        far = []
        for angle in _ANGLES:
            total = 0.0
            for factor, k in self.terms:
                turn = angle if factor > 0.0 else angle + math.pi
                total += abs(factor) * self._integral(
                    k, lambda i, t, g=turn: h.turned(t, a, b, n, g, b * self.parts[i][1]),
                    lambda i, p, q, g=turn: h.bend(p, q, a, b, n, h._line(g, b * self.parts[i][1])))
            far.append(total - rest * math.cos(angle))
        d, out = 2.0 * math.pi / len(far), 0.0
        for v, w in zip(far, far[1:] + far[:1], strict=True):                           # between two neighbours
            out = max(out, min(v, w / math.cos(d)), min(w, v / math.cos(d)))
            if w - v * math.cos(d) > 0.0 and v - w * math.cos(d) > 0.0:
                out = max(out, math.sqrt(v * v + w * w - 2.0 * v * w * math.cos(d)) / math.sin(d))
        return max(0.0, -min(far)), out

    def reached(self, h: _Damped, a: float, b: float, n: int) -> float:
        """What the response certainly reaches at the resonances between a and b."""
        out = 0.0
        for i, (l, u, p) in enumerate(self.groups):
            if len(self.G) == 1 and a <= l and u <= b:                                       # −(weight of this group)
                W = -self._integral(0, lambda j, t, i=i: -1.0 * (j == i) * np.ones_like(t), lambda j, p, q: 0.0 * p)
                out = max(out, W / p * h.at_resonance * l ** (0.5 * n))
        return out

    def peak(self, h: _Damped, lo: float, hi: float, n: int, rtol: float, rest: float = 0.0) -> PartPeak:
        """Largest |ωⁿH − ``rest``|: −ω²H is the relative acceleration, ``rest`` that of the supports."""
        a, b, more = lo * lo, hi * hi, abs(rest)
        least = max(self.reached(h, a, b, n) - more, *(self.polygon(h, v, v, n, rest)[0] for v in (a, b)))
        cuts, wide = {a, b}, 3.0 / h.at_resonance
        for l, u, _ in self.groups[:-1]:
            cuts |= {v for v in (l * (1.0 - wide), u * (1.0 + wide)) if a < v < b}
        at = sorted(cuts)
        pieces = [(self.above(h, c, d, n) + more, c, d, False) for c, d in zip(at[:-1], at[1:], strict=True)]
        while True:
            pieces.sort()
            top, c, d, exact = pieces[-1]
            if top <= (1.0 + rtol) * least or (exact and d / c < 1.0 + 0.05 / h.at_resonance):  # flat: halves the same
                break
            if exact:
                m = math.sqrt(c * d)
                pieces[-1:] = [(min(self.above(h, p, q, n) + more, top), p, q, False) for p, q in ((c, m), (m, d))]
            else:
                near, far = self.polygon(h, c, d, n, rest)
                least, pieces[-1] = max(least, near), (min(top, far), c, d, True)
        return PartPeak(least, top, (math.sqrt(c), math.sqrt(d)), self.frequencies, np.sqrt(self.x))


_ANGLES = [2.0 * math.pi * k / 16 for k in range(16)]
