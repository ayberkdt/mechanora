"""Frequency response functions of a structure: directly, or from its modes with a bound of what they leave out.

    H(ω) = Cᵀ T(iω)⁻¹ B,        T(iω) = Σ_m g_m(iω) K_m + iω(αM + C_v) − ω²M

B: the forces (columns), C: the places that are watched. H is the receptance, iωH the mobility, −ω²H the accelerance;
their inverses, for as many forces as places, are the dynamic stiffness, the impedance and the apparent mass
(:class:`Transfer`). The inverse belongs to the whole set of places: 1/H_ii is something else, the stiffness that one
place shows while the others are free.

**Direct** (:meth:`FrequencyResponse.direct`): one factorisation for each frequency; every damping; a rounding error.

**Modal** (:meth:`FrequencyResponse.modal`): when one modulus function belongs to the whole structure, the modes stay
those of the undamped one. With z = ω² − iωα, ν_i = λ_i + μ, A = K + μM and ẑ = μ + z/g::

    H = Σ_{i≤k} c_i b_i/(g λ_i − z)  +  (1/g) Σ_{j<q} ẑ^j Cᵀ(A⁻¹M)^j R_B,     R_B = A⁻¹B less its part in the k modes.

The first term of the sum is the static answer of the modes left out (mode acceleration); every further one costs one
solution for each force and gains a factor |ẑ|/ν_{k+1}. What still misses is Σ_{i>k} c_i b_i ν_i^{−q−1} · ẑ^q ν_i/(g(ν_i
− ẑ)), so that by Cauchy and Schwarz ::

    |error| ≤ |ẑ|^q/|g| · max_{ν ≥ N} ν/|ν − ẑ| · √(Σ_{i>k} c_i²/ν_i²) √(Σ_{i>k} b_i²/ν_i^{2q}).

Both sums are at hand: they are the masses R_CᵀMR_C and WᵀMW of the vectors that make the terms. N = (a number below
which exactly the k modes lie, by counting) + μ. Nothing is estimated; the bound holds for the discrete structure up to
the rounding of the modes. Above the computed modes it grows and says so. μ > 0 is used for a body that is free or has
buckled, where K has no inverse. With damping ratios ζ_i for the modes instead of a modulus function the same holds with
q ≤ 1 and |λ − ω² + 2iζω√λ| in place of |g(ν − ẑ)|.

**Supports that move.** All together: the motion relative to them is that of the force −M r a₀
(:meth:`FrequencyResponse.base`). Each in its own way, or any point with a prescribed motion: the unknowns stay in the
model and are driven (:meth:`FrequencyResponse.driven`).

**Over a cycle.** The components of a field reach their largest values at different times. For a quadratic measure
xᵀVx of the field Re(x e^{iωt}) the largest value of the cycle is ½(xᴴVx + |xᵀVx|) (:func:`cycle_peak`): the von Mises
stress, or the longest semi-axis of the ellipse that a point runs through. The root of the squared amplitudes,
√(xᴴVx), lies above it by up to a factor √2.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.damping import KelvinVoigt
from toporlogy.fem.modal_analysis import StructuralModel
from toporlogy.references import cite
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness
from toporlogy.solvers.eigen_count import CertifiedModes, SpectrumCounter, certified_modes
from toporlogy.solvers.enclosure import Arc, product
from toporlogy.solvers.reduced_response import ReducedResponse, reduce_response

__all__ = ["FrequencyResponse", "ModalExpansion", "Transfer", "cycle_peak", "phasor"]


# ------------------------------------------------------------------------------------------------------ the result
@dataclass(frozen=True)
class Transfer:
    """Response ``value`` (places, forces, frequencies), complex, to unit forces e^{iωt} at the circular frequencies
    ``omega``; ``bound`` of its error, same shape, where one is known."""

    omega: np.ndarray
    value: np.ndarray
    bound: np.ndarray | None = None

    @property
    def mobility(self) -> np.ndarray:
        """Velocity for a unit force, iωH."""
        return np.asarray(1j * self.omega * self.value)

    @property
    def accelerance(self) -> np.ndarray:
        """Acceleration for a unit force, −ω²H."""
        return np.asarray(-self.omega ** 2 * self.value)

    @property
    def phase(self) -> np.ndarray:
        """Angle of H in rad, continuous along the frequencies as long as they are dense."""
        return np.asarray(np.unwrap(np.angle(self.value), axis=-1))

    @property
    def stiffness(self) -> np.ndarray:
        """Forces for a unit displacement of one place with the others held, H⁻¹ (places, places, frequencies)."""
        H = np.moveaxis(self.value, -1, 0)
        if H.shape[1] != H.shape[2]:
            raise ValueError("the inverse needs as many forces as places, and the same ones")
        return np.moveaxis(np.linalg.inv(H), 0, -1)

    @property
    def impedance(self) -> np.ndarray:
        """Forces for a unit velocity, H⁻¹/(iω)."""
        return np.asarray(self.stiffness / (1j * self.omega))

    @property
    def apparent_mass(self) -> np.ndarray:
        """Forces for a unit acceleration, −H⁻¹/ω²."""
        return np.asarray(-self.stiffness / self.omega ** 2)

    @property
    def singular_values(self) -> np.ndarray:
        """(min(places, forces), frequencies), falling: the first is the largest response, in the root of the sum of
        squares, to forces with the sum of squares one. Two that peak together belong to a repeated resonance."""
        return np.linalg.svd(np.moveaxis(self.value, -1, 0), compute_uv=False).T

    def worst_forces(self, j: int) -> tuple[float, np.ndarray]:
        """(gain, forces): the unit force pattern with the largest response at frequency number ``j``."""
        _, s, Vh = np.linalg.svd(self.value[:, :, j])
        return float(s[0]), Vh[0].conj()


def phasor(field: Callable[[np.ndarray], Any], U: np.ndarray) -> np.ndarray:
    """A linear ``field`` of the displacements (stresses, strains) for complex ones."""
    u = np.asarray(U)
    return np.asarray(field(u.real)) + 1j * np.asarray(field(u.imag))


def cycle_peak(x: np.ndarray, form: np.ndarray | None = None) -> np.ndarray:
    """Largest value over a cycle of √(yᵀVy), y = Re(x e^{iωt}), for amplitudes ``x`` (..., n) and the symmetric V ≥ 0
    ``form`` (None: length of the vector); for stresses give
    :func:`~toporlogy.core.random_vibration.von_mises_form`."""
    x = np.asarray(x, complex)
    y = x if form is None else x @ np.asarray(form, float)
    mean, swing = (x.conj() * y).sum(-1).real, np.abs((x * y).sum(-1))
    return np.asarray(np.sqrt(np.maximum(0.5 * (mean + swing), 0.0)))


# --------------------------------------------------------------------------------------------------- from the modes
@dataclass(frozen=True)
class ModalExpansion:
    """H(ω) from few modes (module notes): eigenvalues ``lam`` (k,), ``residues`` c_i b_i (places, forces, k), the
    ``terms`` S_j of the others, none of which lies below ``below``; ``shift`` μ; ``static`` √(Σc²/ν Σb²/ν) and ``size``
    √(Σc²/ν² Σb²/ν^{2q}); the ``modulus`` function and ``alpha``, or the damping ``ratios`` and the ``worst`` of
    them."""

    lam: np.ndarray
    residues: np.ndarray
    terms: list[np.ndarray]
    below: float
    shift: float
    static: np.ndarray
    size: np.ndarray
    modulus: Any
    alpha: float
    ratios: np.ndarray | None
    worst: float

    def _parts(self, w: Any, g: Any) -> tuple[Any, Any, Any]:
        """(1/d_i, 1/g, ẑ) for arrays or arcs."""
        lam = self.lam[:, None]
        if self.ratios is not None:
            z = w * w
            d = -z + w * (2j * (self.ratios * np.sqrt(np.maximum(self.lam, 0.0)))[:, None]) + lam
            return d, None, self.shift + z
        z = w * w - 1j * self.alpha * w
        return g * lam - z, g, z

    def contributions(self, omega: Any) -> np.ndarray:
        """(places, forces, k + 1, frequencies): what each mode adds to H, and the others together at the end."""
        w = _positive(omega)
        g = None if self.ratios is not None else np.array([complex(self.modulus(1j * x)) for x in w])
        d, _, z = self._parts(w, g)
        each = self.residues[..., None] / d
        rest = np.zeros((*self.residues.shape[:2], w.size), complex)
        for j, S in enumerate(self.terms):
            rest = rest + S[:, :, None] * (1.0 if g is None else (self.shift + z / g) ** j / g)
        return np.concatenate([each, rest[:, :, None]], axis=2)

    def __call__(self, omega: Any) -> Transfer:
        w = _positive(omega)
        return Transfer(w, self.contributions(w).sum(axis=2), self.bound(w))

    def bound(self, omega: Any) -> np.ndarray:
        """(places, forces, frequencies): the modes left out change H by no more."""
        w, N, q = _positive(omega), self.below, len(self.terms)
        if self.ratios is not None:
            if not math.isfinite(N):
                return np.zeros((*self.size.shape, w.size))
            # ν/|d| ≤ ν/(λ − ω²) falls with λ beyond ω²; with the static term 1/d − 1/ν = (μ + ω² − 2iζω√λ)/(ν d)
            near = np.where(w ** 2 < N, 1.0 / np.maximum(N - w ** 2, 1e-300), np.inf)
            if not q:
                return np.asarray(self.static[:, :, None] * (N + self.shift) * near)
            return np.asarray((self.size[:, :, None] * (self.shift + w ** 2) * (N + self.shift)
                               + self.static[:, :, None] * 2.0 * self.worst * w * math.sqrt(N)) * near)
        g = np.array([complex(self.modulus(1j * x)) for x in w])
        h = self.shift + (w ** 2 - 1j * w * self.alpha) / g
        return np.asarray(self.size[:, :, None] * np.abs(h) ** q / np.abs(g) * _largest(h, N + self.shift))

    def arc(self, lo: np.ndarray, hi: np.ndarray, order: int = 0) -> tuple[Arc, np.ndarray]:
        """(iω)^``order`` H on the intervals [lo, hi] as an :class:`~toporlogy.solvers.enclosure.Arc`, and the bound of
        what is left out there (root of the sum of squares over places and forces)."""
        w = Arc.variable(lo, hi)
        g = None
        if self.ratios is None:
            f, h = self.modulus, w.h
            m = 1j * w.value.real
            g = Arc(np.asarray(f(m), complex), 1j * np.asarray(f.rate(m), complex), 0.5 * h * h * f.curvature(lo, hi),
                    h)
        d, _, z = self._parts(w, g)
        H = product(self.residues, d.inverse)
        if g is None:
            for S in self.terms:
                H = H + S[:, :, None]
            out = np.sqrt((self.bound(hi) ** 2).sum(axis=(0, 1)))
        else:
            flat = g.inverse
            v = z * flat + self.shift
            for j, S in enumerate(self.terms):
                H = H + (v.power(j) * flat) * S[:, :, None]
            N = self.below + self.shift
            swing = (np.abs(v.slope) * v.h + v.rest) / N if math.isfinite(N) else np.zeros(lo.shape)
            low = 1.0 / _largest(v.value, N) - swing
            far = np.where(low > 0.0, 1.0 / np.maximum(low, 1e-300), np.inf)
            out = float(np.linalg.norm(self.size)) * v.largest ** len(self.terms) * flat.largest * far
        turn = (1j * w).power(order)
        return H * turn, np.asarray(out * hi ** order)


# --------------------------------------------------------------------------------------------------- the structure
class FrequencyResponse:
    """Frequency responses of ``structure`` (module notes).

    ``damping``: modulus function of the whole structure (:mod:`toporlogy.core.damping`); or ``parts``
    [(K_m, function), ...] on the free unknowns with one for each material (None: elastic). ``alpha``: damping
    proportional to the mass, 1/time; ``viscous``: matrix of dampers on the free unknowns; ``ratios``: damping ratio of
    each mode, or one, instead of ``damping`` (modal answers only)."""

    def __init__(self, structure: StructuralModel, damping: Any = None,
                 parts: Sequence[tuple[Any, Any]] | None = None, alpha: float = 0.0, viscous: Any = None,
                 ratios: Any = None) -> None:
        if parts is not None and damping is not None:
            raise ValueError("give one damping for the structure, or parts with their own")
        if ratios is not None and (damping is not None or parts is not None or viscous is not None or alpha):
            raise ValueError("damping ratios of the modes stand alone")
        if not (math.isfinite(alpha) and alpha >= 0.0):
            raise ValueError("alpha must be >= 0")
        self.structure, self.alpha, self.viscous = structure, float(alpha), viscous
        self.parts = [(structure.K, damping)] if parts is None else list(parts)
        z = None if ratios is None else np.atleast_1d(np.asarray(ratios, float))
        if z is not None and not ((z >= 0.0) & (z < 1.0)).all():
            raise ValueError("damping ratios 0 <= zeta < 1 are required")
        self.ratios = z
        C = None if viscous is None else sp.csr_matrix(viscous)
        if self.alpha:
            C = sp.csr_matrix(self.alpha * structure.M if C is None else C + self.alpha * structure.M)
        self.operator = DynamicStiffness(structure.M, self.parts, C, structure.order)
        self._modes: CertifiedModes | None = None
        self._others: dict[int, tuple[float, Callable[[np.ndarray], np.ndarray]]] = {}

    # ----------------------------------------------------------------------------------------- forces and places
    def pattern(self, where: Any) -> np.ndarray:
        """(n_free, m) from degrees of freedom of the whole structure (one column each) or from columns (ndof, m)."""
        s = self.structure
        a = np.asarray(where)
        if a.dtype.kind in "iu" and a.ndim <= 1:
            d = np.atleast_1d(a).astype(np.int64)
            if d.size and (d.min() < 0 or d.max() >= s.ndof):
                raise ValueError(f"degrees of freedom lie in [0, {s.ndof})")
            full = np.zeros((s.ndof, d.size))
            full[d, np.arange(d.size)] = 1.0
        else:
            full = np.asarray(where, float)
            full = full[:, None] if full.ndim == 1 else full
            if full.shape[0] != s.ndof:
                raise ValueError(f"columns need {s.ndof} rows, got {full.shape[0]}")
        return s.on_free(full)

    def direct(self, omega: Any, forces: Any, places: Any = None) -> Transfer:
        """One solution for each frequency; ``places`` None: all degrees of freedom."""
        if self.ratios is not None:
            raise ValueError("damping ratios belong to modes: use modal")
        w, B = _positive(omega), self.pattern(forces)
        C = None if places is None else self.pattern(places)
        rows = []
        for x in w:
            U = self.operator.solve(1j * x, B)
            rows.append(self.structure.on_all(U) if C is None else C.T @ U)
        return Transfer(w, np.stack(rows, axis=-1))

    def field(self, omega: float, forces: Any, k: int = 20) -> np.ndarray:
        """(n, forces) motions of all degrees of freedom at one frequency: from one solution, with damping ratios from
        the ``k`` lowest modes and the static answer of the others."""
        if self.ratios is None:
            return np.asarray(self.direct(omega, forces).value[..., 0])
        w, B, m = float(_positive(omega)[0]), self.pattern(forces), self.modes(k)
        z = np.broadcast_to(self.ratios, m.lam.shape) if self.ratios.size == 1 else self.ratios[:m.lam.size]
        d = m.lam - w * w + 2j * z * w * np.sqrt(np.maximum(m.lam, 0.0))
        return self.structure.on_all(m.Phi @ ((m.Phi.T @ B) / d[:, None]) + self.beyond(k)[1](B))

    # ---------------------------------------------------------------------------------------------------- modes
    @property
    def coupled(self) -> bool:
        """True when the damping couples the undamped modes: materials of different damping, or single dampers."""
        g = self.parts[0][1]
        return self.viscous is not None or any(q is not g and q != g for _, q in self.parts[1:])

    @property
    def modulus(self) -> Any:
        """The one modulus function of the whole structure; refused when there are several, or dampers."""
        g = self.parts[0][1]
        if self.coupled:
            raise ValueError("materials with different damping, or single dampers, couple the modes: use reduced, or "
                             "direct")
        return KelvinVoigt(0.0) if g is None else g

    def modes(self, k: int) -> CertifiedModes:
        """The ``k`` lowest modes, counted; kept until more are asked for."""
        if self._modes is None or self._modes.lam.size < k:
            s = self.structure
            self._modes = certified_modes(s.K, s.M, k, s.order, s.blocks)
        return self._modes

    def beyond(self, k: int) -> tuple[float, Callable[[np.ndarray], np.ndarray]]:
        """(μ, b ↦ (K + μM)⁻¹b less its part in the ``k`` lowest modes): the static answer of the others. μ = 0 unless K
        has no inverse."""
        s, m = self.structure, self.modes(k)
        lam, Phi = m.lam, m.Phi
        if lam.size in self._others:
            return self._others[lam.size]
        mu = 0.0
        if not m.lower[0] > 1e-6 * min(m.below, float(lam[-1])):
            mu = max(0.0, -float(m.lower[0])) + 1e-3 * (m.below if math.isfinite(m.below) else float(lam[-1]))
        A = SpectrumCounter(s.K, s.M, s.order, s.blocks).at(-mu)

        def rest(b: np.ndarray) -> np.ndarray:
            x = A.refined(b)
            return np.asarray(x - Phi @ (Phi.T @ (s.M @ x)))
        self._others = {lam.size: (mu, rest)}
        return mu, rest

    @cite("craig_kurdila_2006", note="mode acceleration; the series and its bound are derived here")
    def expansion(self, forces: Any, places: Any, k: int = 20, corrections: int = 1) -> ModalExpansion:
        """What the ``k`` lowest modes and ``corrections`` ≥ 0 further terms say about these forces and places."""
        B, C = self.pattern(forces), self.pattern(places)
        q = int(corrections)
        if q < 0 or (self.ratios is not None and q > 1):
            raise ValueError("corrections >= 0 (with damping ratios 0 or 1) are required")
        g = None if self.ratios is not None else self.modulus
        s, m = self.structure, self.modes(k)
        lam, Phi = m.lam, m.Phi
        mu, rest = self.beyond(k)
        same = B.shape == C.shape and np.array_equal(B, C)
        W = [rest(B)]
        for _ in range(q - 1):
            W.append(rest(s.M @ W[-1]))
        V = W[0] if same else rest(C)

        def mass(x: np.ndarray, y: np.ndarray) -> np.ndarray:
            return np.maximum(np.einsum("ij,ij->j", x, s.M @ y), 0.0)
        static = np.sqrt(np.outer(np.maximum(np.einsum("ij,ij->j", C, V), 0.0),                   # Σ c²/ν, Σ b²/ν
                                  np.maximum(np.einsum("ij,ij->j", B, W[0]), 0.0)))
        a = (q - 1) // 2                                                               # equal shares for equal patterns
        right = mass(W[a], W[q - 1 - a]) if same and q else mass(W[-1], W[-1])
        size = static if q == 0 else np.sqrt(np.outer(right if same else mass(V, V), right))
        zeta, worst = None, 0.0
        if self.ratios is not None:
            worst = float(self.ratios.max())
            zeta = np.broadcast_to(self.ratios, lam.shape) if self.ratios.size == 1 else self.ratios[:lam.size]
            if zeta.size < lam.size:
                raise ValueError(f"{lam.size} modes and {zeta.size} damping ratios")
        return ModalExpansion(lam, np.einsum("ip,im->pmi", Phi.T @ C, Phi.T @ B), [C.T @ x for x in W[:q]], m.below, mu,
                              static, size, g, self.alpha, zeta, worst)

    def modal(self, omega: Any, forces: Any, places: Any, k: int = 20, corrections: int = 1) -> Transfer:
        """From the ``k`` lowest modes and ``corrections`` ≥ 0 terms for the others, with the bound (module notes)."""
        return self.expansion(forces, places, k, corrections)(_positive(omega))

    def reduced(self, forces: Any, places: Any, lo: float, hi: float, rtol: float = 1e-6, k: int | None = None
                ) -> ReducedResponse:
        """A small model for the band [lo, hi] with a bound of its error, for materials with a damping of their own and
        for single dampers (:mod:`toporlogy.solvers.reduced_response`). It starts from ``k`` undamped modes (None: those
        up to 1.5 times ``hi``) and the static answers, and adds full solutions until the bound is ``rtol`` of the
        largest response."""
        if self.ratios is not None:
            raise ValueError("damping ratios belong to modes: use modal")
        s = self.structure
        if s.order is None or s.blocks is None:
            counter = SpectrumCounter(s.K, s.M)
            order, blocks = counter.order, counter.blocks
        else:
            order, blocks = s.order, s.blocks
        n, most = 10 if k is None else int(k), s.free.size - 2
        m = self.modes(min(n, most))
        while k is None and m.below < (1.5 * hi) ** 2 and m.lam.size < most:
            n *= 2
            m = self.modes(min(n, most))
        B, C = self.pattern(forces), self.pattern(places)
        elastic = m.lam[m.lam > 1e-9 * abs(m.lam[-1])]
        x = self.operator.solve(0.1j * math.sqrt(float(elastic[0])), np.hstack([B, C]))
        return reduce_response(self.operator, B, C, lo, hi, order, blocks, rtol, [m.Phi, x.real])

    # ------------------------------------------------------------------------------------------- moving supports
    def moving_base(self, direction: Any, places: Any) -> tuple[np.ndarray, np.ndarray]:
        """(load, rigid): the force −M r (ndof, 1) on the relative motion for a unit acceleration of all supports along
        ``direction``, and what the ``places`` (p, 1) would do if the structure were rigid."""
        s = self.structure
        v = np.asarray(direction, float).reshape(-1)
        r = np.zeros(s.ndof)
        r[s.places()[:, :v.size]] = v / np.linalg.norm(v)
        load = -np.asarray(s.whole @ r).reshape(-1, 1)
        a = np.asarray(places)
        rigid = r[np.atleast_1d(a)] if a.dtype.kind in "iu" and a.ndim <= 1 else np.asarray(places, float).reshape(
            s.ndof, -1).T @ r
        return load, np.asarray(rigid)[:, None]

    def base(self, omega: Any, direction: Any, places: Any, k: int | None = None, corrections: int = 1) -> Transfer:
        """Absolute acceleration of ``places`` for a unit acceleration of all supports along ``direction``; the
        magnitude is the transmissibility. ``k``: from so many modes, with a bound; None: directly. Mass-proportional
        damping acts on the motion relative to the supports."""
        load, rigid = self.moving_base(direction, places)
        t = self.direct(omega, load, places) if k is None else self.modal(omega, load, places, k, corrections)
        return Transfer(t.omega, rigid[:, :, None] + t.accelerance,
                        None if t.bound is None else t.omega ** 2 * t.bound)

    def driven(self, omega: float, dofs: Any, motion: Any, forces: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """(motion of all degrees of freedom, forces on ``dofs``) when these are moved by ``motion`` e^{iωt}. The driven
        degrees of freedom must not be held by the supports of the model."""
        if self.ratios is not None:
            raise ValueError("damping ratios belong to modes")
        s = self.structure
        place = np.full(s.ndof, -1, np.int64)
        place[s.free] = np.arange(s.free.size)
        d = place[np.atleast_1d(np.asarray(dofs, np.int64))]
        if (d < 0).any():
            raise ValueError("a driven degree of freedom is held by a support of the model, or follows others")
        U, f = self.operator.driven(1j * float(omega), d, np.asarray(motion),
                                    None if forces is None else self.pattern(forces))
        return s.on_all(U), f


def _largest(h: np.ndarray, N: float) -> np.ndarray:
    """max of ν/|ν − h| over ν ≥ N. With t = 1/ν it is 1/|1 − ht|, and |1 − ht| is smallest at t = Re h/|h|² ∈ (0, 1/N]
    or at 1/N."""
    if not math.isfinite(N):
        return np.ones(h.size)
    size = np.maximum(np.abs(h) ** 2, 1e-300)
    t = np.clip(h.real / size, 0.0, 1.0 / N)
    return np.asarray(1.0 / np.maximum(np.abs(1.0 - h * t), 1e-300))


def _positive(omega: Any) -> np.ndarray:
    w = np.atleast_1d(np.asarray(omega, float))
    if w.ndim != 1 or not w.size or not np.isfinite(w).all() or (w < 0.0).any():
        raise ValueError("circular frequencies >= 0 are required")
    return w
