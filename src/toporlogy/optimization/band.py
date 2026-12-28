"""Design responses for a whole band of frequencies: peaks, mean square, stress, and bands without a resonance.

``HarmonicResponse`` looks at the frequencies in a list. Between two of them an optimiser can hide a resonance, and it
does. The responses of this module see the band.

**Peaks** (:class:`BandPeak`). A small model of the present design (:mod:`toporlogy.solvers.reduced_response`: modes,
static answers, a bound of the error) gives the response at every frequency for microseconds. Its local maxima v_i in
the band, and the ends of the band where the response grows towards them, are put together to (Σ v_i^p)^{1/p}. A maximum
over the frequency has the derivative of the response at the fixed frequency (envelope theorem), so that each v_i is
differentiable; two frequencies that cross are of no concern, because the response does not know the number of a mode.
A peak that appears or vanishes changes the sum by a jump of the size of its own share.

**Mean square** (:class:`BandMeanSquare`). √∫S(f)|H|²df with Gauss points between the frequencies of a grid that is
dense at every resonance; for a random excitation with the density S this is the RMS value of the response.

**Derivatives** need no further solution: with u ≈ Vy_b and λ ≈ Vy_c the sum Σ_q s_q λ_qᵀ(dT)u_q over any number of
frequencies is Σ_ij P_ij v_iᵀ(dA)v_j with a small matrix P, and its eigenvectors turn it into element energies of as
many vectors as V has. The error of a derivative goes with the root of the error of the value, so that the small model
is made to the square of ``rtol``; six real solutions for each force bring it there, a full one at a frequency is rare.

**Stress** (:class:`BandStress`): the frequencies of the largest stress are found with the small model; the value and
its derivative come from full solutions at these frequencies.

**No resonance in a band** (:class:`ExcludedBand`): 1 − min_i |λ_i − λ_c|/λ_d ≤ 0 with the middle λ_c and half the width
λ_d of the band in λ = ω². A symmetric function of all modes up to beyond the band, so that crossings and double modes
do no harm. It moves a frequency to the nearer side; which side is better it does not know. With squares, which are
smooth in the middle, a frequency in the middle of the band has no derivative at all, and a study went astray there.
Begin with a design whose frequencies lie where they shall stay: a uniform grey start lies far below. Give the void a
stiffness that holds thin material (``emin_ratio`` 1e-3): a patch of density 0.02 between empty elements of stiffness
1e-9 vibrates by itself at almost zero frequency, inside every band.

**Raising the first frequency is another aim.** It lowers the response below the first resonance and says nothing about
the response above it, about antiresonances, or about how strongly a mode is excited
(``docs/foundations/prereg/DY14_band_design.md`` has the comparison).
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from typing import Any

import numpy as np
import scipy.optimize as sopt
import torch

from toporlogy.core.random_vibration import PSD, von_mises_form
from toporlogy.fem.harmonic import HarmonicElasticity
from toporlogy.optimization.dynamics import eigenvalues
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.optimization.stress import centroid_stress
from toporlogy.references import cite
from toporlogy.solvers.dynamic_stiffness import DynamicStiffness
from toporlogy.solvers.reduced_response import ReducedResponse, reduce_response

__all__ = ["BandMeanSquare", "BandPeak", "BandStress", "ExcludedBand"]

_KINDS = {"displacement": 0, "velocity": 1, "acceleration": 2}
_GAUSS = np.polynomial.legendre.leggauss(4)


class _Design:
    """The small model of one design and its scalar response v(ω) = Σ_c W_c |h_c(ω)| ω^n."""

    def __init__(self, r: _BandResponse, E: np.ndarray, rho: np.ndarray, F: np.ndarray | None, lo: float, hi: float
                 ) -> None:
        self.r, m = r, r.model.modal
        fr, d = r.model.free, r.model.domain
        self.rigid = np.zeros(d.ndof) if r.base is None else np.tile(np.asarray(r.base, float), d.nn)
        if r.base is None:
            if F is None:
                raise ValueError("a band response needs load cases, or a moving base")
            B = np.asarray(F, float).reshape(d.ndof, -1)
        else:
            B = r.model.base_load(rho, np.asarray(r.base, float))[:, None]
        C = B if r.dofs is None else np.zeros((d.ndof, 1))
        if r.dofs is not None and r.coefficients is not None:
            np.add.at(C[:, 0], r.dofs, r.coefficients)
        self.W = np.ones(B.shape[1]) if r.case_weights is None else r.case_weights
        if self.W.size != B.shape[1]:
            raise ValueError(f"{self.W.size} case weights for {B.shape[1]} load cases")
        K, M = m.stiffness(E), m.mass_matrix(rho)
        damp = r.model.damping
        T = DynamicStiffness(M, [(K, damp.modulus)], damp.alpha * M if damp.alpha else None,
                             m.elastic.elimination_order())
        most = m.n_free - 1
        while True:                                                             # all modes up to twice the band
            k = min(r.modes, most)
            lam, Phi = m.solve_numpy(E, rho, k)
            if lam[-1] >= (2.0 * hi) ** 2 or k == most:
                break
            r.modes = 2 * k
        r.modes = max(6, min(r.modes, int(np.searchsorted(lam, (2.0 * hi) ** 2)) + 4))
        self.model: ReducedResponse = reduce_response(
            T, B[fr], C[fr], lo, hi, m.elastic.elimination_order(), m.elastic.elimination_blocks(), r.rtol ** 2, [Phi],
            krylov=6)
        self.absolute = float(C[:, 0] @ self.rigid) if r.absolute else 0.0
        self.V = self.model.V

    def parts(self, w: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """(θ, y_u (ω, r, cases), y_λ (ω, r, cases), h (ω, cases)), h without the factor ω^n."""
        th, yb, yc, H = self.model.coordinates(w)
        if self.r.dofs is None:
            return th, yb, yb, np.einsum("wcc->wc", H)
        h = H[:, 0, :]
        if self.r.absolute:
            h = self.absolute - (w ** 2)[:, None] * h
        return th, yb, np.broadcast_to(yc, yb.shape), h

    def value(self, w: Any) -> np.ndarray:
        x = np.atleast_1d(np.asarray(w, float))
        out = [np.abs(self.parts(p)[3]) @ self.W * p ** self.r.order for p in np.array_split(
            x, max(1, math.ceil(x.size / 400)))]
        return np.concatenate(out)

    def slope(self, w: float) -> float:
        """dv/dω."""
        x, n = np.array([float(w)]), self.r.order
        th, yu, yl, h = self.parts(x)
        damp, S = self.r.model.damping, self.model.small
        dT = 1j * complex(damp.modulus.rate(1j * w)) * S[0] - 2.0 * w * S[-1] + (1j * S[1] if len(th) == 3 else 0.0)
        dh = -np.einsum("ic,ij,jc->c", yl[0], dT, yu[0], optimize=True)
        if self.r.absolute:
            dh = -2.0 * w * (self.absolute - h[0]) / w ** 2 - w ** 2 * dh
        size = np.maximum(np.abs(h[0]), 1e-300)
        return float(self.W @ (np.real(h[0].conj() * dh) / size * w ** n + (n * w ** (n - 1) if n else 0.0) * size))

    def gradient(self, w: np.ndarray, a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Σ_q a_q dv(ω_q)/d(E, ρ) for the moduli and densities of the elements."""
        m, r = self.r.model.modal, self.V.shape[1]
        PK, PM, load = np.zeros((r, r)), np.zeros((r, r)), np.zeros(r)
        for x, b in zip(*(np.array_split(v, max(1, math.ceil(w.size / 400))) for v in (w, a)), strict=True):
            th, yu, yl, h = self.parts(x)
            size = np.abs(h)
            s = b[:, None] * self.W * (x ** self.r.order)[:, None] * np.where(size > 0.0, h.conj() / np.where(
                size > 0.0, size, 1.0), 0.0)
            if self.r.absolute:
                s = -s * (x ** 2)[:, None]
            stiff = th[0]                                                                 # T = θ₀K + (θ_C) αM + θ_M M
            mass = th[-1] + (self.r.model.damping.alpha * th[1] if len(th) == 3 else 0.0)
            PK += np.einsum("wc,w,wic,wjc->ij", s, stiff, yl, yu, optimize=True).real
            PM += np.einsum("wc,w,wic,wjc->ij", s, mass, yl, yu, optimize=True).real
            load += np.einsum("wc,wic->i", s, yl).real
        out = []
        for P, which in ((PK, 0), (PM, 1)):
            sig, Z = np.linalg.eigh(0.5 * (P + P.T))
            out.append(-m.element_modal_energies(m.full_modes(self.V @ Z))[which] @ sig)
        if self.r.base is not None:                                                       # the load is −M r
            v = m.full_modes((self.V @ load)[:, None])[:, 0]
            out[1] = out[1] - m.mgeom * np.einsum("ea,ab,eb->e", v[m.edof], m.ME, self.rigid[m.edof], optimize=True)
        return out[0], out[1]


class _Value(torch.autograd.Function):
    """A number with its derivatives, computed outside of the graph."""

    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, rho: torch.Tensor, value: float, dE: np.ndarray, dr: np.ndarray
                ) -> torch.Tensor:
        ctx.d = tuple(torch.as_tensor(d, dtype=t.dtype, device=t.device) for d, t in ((dE, E), (dr, rho)))
        return torch.tensor(value, dtype=torch.float64, device=E.device)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[Any, ...]:
        return g * ctx.d[0], g * ctx.d[1], None, None, None


class _BandResponse(Response):
    """What the responses to vibration in a band share. ``bands``: (f₁, f₂) in Hz, one or several; ``dofs`` None:
    dynamic compliance |Fᵀu| of the load cases, else the amplitude |Σ_i c_i u_i|; ``base``: unit vector of a unit
    acceleration of the supports instead of the loads; ``kind``: displacement | velocity | acceleration. With a base,
    displacement and velocity are relative to it and the acceleration is absolute: the transmissibility."""

    needs: frozenset[str] = frozenset()

    def __init__(self, model: HarmonicElasticity, bands: Any, dofs: np.ndarray | None = None,
                 coefficients: np.ndarray | None = None, base: np.ndarray | None = None, kind: str = "displacement",
                 case_weights: Any = None, rtol: float = 1e-4, name: str = "band") -> None:
        b = np.atleast_2d(np.asarray(bands, float))
        if b.ndim != 2 or b.shape[1] != 2 or not (np.isfinite(b).all() and (b[:, 0] > 0.0).all() and (
                b[:, 0] < b[:, 1]).all()):
            raise ValueError("a band is [f1, f2] with 0 < f1 < f2, in Hz")
        if kind not in _KINDS:
            raise ValueError(f"kind: one of {sorted(_KINDS)}")
        if base is not None and dofs is None:
            raise ValueError("a moving base has no dynamic compliance: give the displacement to watch")
        c = model.damping
        if c.eta == 0.0 and c.alpha == 0.0 and c.beta == 0.0:
            raise ValueError("a band response needs damping: without it the peaks are infinite")
        self.model, self.bands, self.dofs, self.base, self.rtol, self.name = model, b, dofs, base, float(rtol), name
        self.coefficients = None if dofs is None else np.ones(len(dofs)) if coefficients is None else np.asarray(
            coefficients, float)
        self.absolute = base is not None and kind == "acceleration"
        self.order = 0 if self.absolute else _KINDS[kind]
        still = "energy" if dofs is None else "length" if base is None else "time^2"
        self.meaning = Meaning("1" if self.absolute else {0: still, 1: f"{still}/time", 2: f"{still}/time^2"}[
            self.order], "kinks", "where a peak appears, vanishes or reaches an end of the band", ("linear_vibration",))
        self.case_weights = None if case_weights is None else np.asarray(case_weights, float).reshape(-1)
        self.modes = 10
        self.found: list[tuple[float, float]] = []

    def _fields(self, ctx: EvalContext) -> tuple[torch.Tensor, torch.Tensor, np.ndarray, np.ndarray]:
        act = torch.as_tensor(ctx.domain.active_elements, dtype=torch.long, device=ctx.E.device)
        E, rho = ctx.E.reshape(-1)[act], self.model.modal.density(ctx.xphys).reshape(-1)[act]
        return E, rho, E.detach().cpu().double().numpy(), rho.detach().cpu().double().numpy()

    def _designs(self, e: np.ndarray, r: np.ndarray, F: Any) -> list[tuple[_Design, float, float]]:
        """One small model for all bands, which are refined where they are."""
        lo, hi = (2.0 * math.pi * float(v) for v in (self.bands[:, 0].min(), self.bands[:, 1].max()))
        d = _Design(self, e, r, F, lo, hi)
        return [(d, 2.0 * math.pi * float(a), 2.0 * math.pi * float(b)) for a, b in self.bands]


def _peaks(f: Callable[[Any], np.ndarray], x: np.ndarray, floor: float = 1e-3, slope: Callable[[float], float] | None
           = None) -> list[tuple[float, float]]:
    """(place, value) of the local maxima of ``f`` on the sorted grid ``x`` and of its ends, refined; those below
    ``floor`` of the largest are left out. At a sharp resonance the derivative of the response at a fixed frequency is Q
    times larger beside the peak than on it; with ``slope`` the place is found to rounding."""
    v = f(x)
    out = [(float(x[j]), float(v[j])) for j, k in ((0, 1), (-1, -2)) if v[j] > v[k]]
    for j in np.flatnonzero((v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:])) + 1:
        if v[j] >= floor * v.max() and slope is not None and slope(float(x[j - 1])) > 0.0 > slope(float(x[j + 1])):
            at = float(sopt.brentq(slope, x[j - 1], x[j + 1], xtol=1e-300, rtol=8.9e-16))
            out.append((at, float(f(at)[0])))
        elif v[j] >= floor * v.max():
            best = sopt.minimize_scalar(lambda q: -float(f(q)[0]), bounds=(x[j - 1], x[j + 1]), method="bounded",
                                        options={"xatol": 1e-9 * float(x[j])})
            out.append((float(best.x), -float(best.fun)))
    return [p for p in out if p[1] >= floor * max(q[1] for q in out)]


class BandPeak(_BandResponse):
    """(Σ v_i^p)^{1/p} over the peaks of the response in the bands (module notes); between the largest peak and
    n^{1/p} times it. ``found``: (Hz, value) of the peaks of the last evaluation."""

    def __init__(self, model: HarmonicElasticity, bands: Any, p: float = 12.0, **kw: Any) -> None:
        super().__init__(model, bands, **{"name": "band_peak", **kw})
        if not p >= 1.0:
            raise ValueError("p >= 1 is required")
        self.p = float(p)

    @cite("danskin_1967", note="derivative of a maximum over a parameter")
    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        E, rho, e, r = self._fields(ctx)
        at, v = [], []
        for d, lo, hi in self._designs(e, r, None if self.base is not None else ctx.F):
            x = d.model.grid()
            x = np.unique(np.concatenate([[lo], x[(x > lo) & (x < hi)], [hi]]))
            for place, high in _peaks(d.value, x, slope=d.slope):
                at.append(place)
                v.append(high)
        w, a = np.array(at), np.array(v)
        top = float(a.max())
        J = top * float(((a / top) ** self.p).sum() ** (1.0 / self.p))
        self.found = [(float(x / (2.0 * math.pi)), float(y)) for x, y in zip(w, a, strict=True)]
        dE, dr = d.gradient(w, (a / J) ** (self.p - 1.0))
        return _Value.apply(E, rho, J, dE, dr)


class BandMeanSquare(_BandResponse):
    """√∫ S(f) v² df over the bands; ``spectrum``: one-sided density (None: 1 in every band)."""

    def __init__(self, model: HarmonicElasticity, bands: Any, spectrum: PSD | None = None, **kw: Any) -> None:
        super().__init__(model, bands, **{"name": "band_rms", **kw})
        self.meaning = Meaning(self.meaning.quantity, assumes=("linear_vibration", "gaussian_and_stationary"))
        self.spectrum = spectrum

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        E, rho, e, r = self._fields(ctx)
        w_all, q_all = [], []
        for d, lo, hi in self._designs(e, r, None if self.base is not None else ctx.F):
            x = d.model.grid()
            corners = np.zeros(0) if self.spectrum is None else 2.0 * math.pi * np.array(self.spectrum.frequency)
            g = np.unique(np.concatenate([[lo, hi], x, corners]))
            g = g[(g >= lo) & (g <= hi)]
            m, h = 0.5 * (g[1:] + g[:-1]), 0.5 * (g[1:] - g[:-1])
            w = (m[:, None] + h[:, None] * _GAUSS[0]).ravel()
            q = (h[:, None] * _GAUSS[1]).ravel() / (2.0 * math.pi)
            w_all.append(w)
            q_all.append(q if self.spectrum is None else q * self.spectrum(w / (2.0 * math.pi)))
        w, q = np.concatenate(w_all), np.concatenate(q_all)
        v = d.value(w)
        J = math.sqrt(float(q @ v ** 2))
        self.found = [(float(w[np.argmax(v)] / (2.0 * math.pi)), float(v.max()))]
        dE, dr = d.gradient(w, q * v / J)
        return _Value.apply(E, rho, J, dE, dr)


class BandStress(_BandResponse):
    """(Σ_i Σ_e (x̄_e^a s_e(ω_i))^P)^{1/P}: largest von Mises stress over a cycle at the element centres, relaxed with
    the density, at the frequencies where the sum over the elements has its peaks in the bands (at most ``most`` of
    them). ``E0``: modulus of the solid. Several load cases vibrate one after the other."""

    def __init__(self, model: HarmonicElasticity, bands: Any, E0: float = 1.0, P: float = 8.0, relax: float = 0.5,
                 most: int = 3, base: np.ndarray | None = None, **kw: Any) -> None:
        super().__init__(model, bands, **{"name": "band_stress", **kw})
        self.meaning = Meaning("force/length^2" if self.base is None else "mass/length^2", "kinks", self.meaning.where,
                               ("linear_vibration",))
        if not (P >= 1.0 and relax > 0.0 and most >= 1):
            raise ValueError("P >= 1, relax > 0 and most >= 1 are required")
        if model.modal.nu is None:
            raise ValueError("the stress response is written for an isotropic solid")
        self.base = base
        self.E0, self.P, self.relax, self.most = float(E0), float(P), float(relax), int(most)

    def _sum(self, U: torch.Tensor, x: torch.Tensor) -> torch.Tensor:
        """Σ over elements and cases of (x̄^a s)^P for complex displacements (ndof, cases)."""
        d, nu = self.model.domain, float(self.model.modal.nu or 0.0)
        a, b = (centroid_stress(d, V, nu, self.E0) for V in (U.real, U.imag))                     # (ne, nv, cases)
        V = torch.as_tensor(von_mises_form(a.shape[1]), dtype=a.dtype)
        form = lambda p, q: torch.einsum("evc,vw,ewc->ec", p, V, q)                                # noqa: E731
        aa, bb, ab = form(a, a), form(b, b), form(a, b)
        sq = 0.5 * (aa + bb + torch.sqrt((aa - bb) ** 2 + 4.0 * ab ** 2 + 1e-60))
        return ((x[:, None] ** (2.0 * self.relax) * sq) ** (0.5 * self.P)).sum()

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        E, rho, e, r = self._fields(ctx)
        F = None if self.base is not None else np.asarray(ctx.F, float)
        act = torch.as_tensor(ctx.domain.active_elements, dtype=torch.long)
        x = ctx.xphys.reshape(-1)[act]
        still, m = x.detach(), self.model.modal
        peaks: list[tuple[float, float]] = []
        with torch.no_grad():
            for d, lo, hi in self._designs(e, r, F):
                def size(q: Any, d: _Design = d) -> np.ndarray:
                    y = d.model.coordinates(np.atleast_1d(np.asarray(q, float)))[1]
                    return np.array([float(self._sum(torch.from_numpy(m.full_modes(d.V @ v.real) + 1j * m.full_modes(
                        d.V @ v.imag)), still)) ** (1.0 / self.P) for v in y])
                g = d.model.grid()
                g = np.unique(np.concatenate([[lo], g[(g > lo) & (g < hi)][::8], [hi]]))
                peaks += _peaks(size, g, 0.3)
        peaks = sorted(peaks, key=lambda p: -p[1])[:self.most]
        self.found = [(p / (2.0 * math.pi), v) for p, v in peaks]
        U = self.model.solve(E, rho, F, [p for p, _ in peaks], self.base)
        total = sum((self._sum(U[:, :, i], x) for i in range(len(peaks))), torch.zeros((), dtype=torch.float64))
        return total ** (1.0 / self.P)


class ExcludedBand(Response):
    """1 − min_i |λ_i − λ_c|/λ_d with a smooth lower bound of the minimum over the natural frequencies: ≤ 0 only when
    none of them lies in the band [f₁, f₂] (Hz). ``n_modes``: number of modes to begin with; more are computed until the
    last one is so far beyond the band that a further one could not change the value."""

    needs = frozenset({"modes"})
    name = "excluded_band"
    meaning = Meaning("1", "kinks", "where a natural frequency lies in the middle of the band", ("linear_vibration",))

    def __init__(self, band: Sequence[float], n_modes: int = 6, rho: float = 30.0, factor: float = 1.0) -> None:
        lo, hi = (float(v) for v in band)
        if not 0.0 <= lo < hi:
            raise ValueError("0 <= f1 < f2 is required")
        if n_modes < 1 or not rho > 0.0 or not factor > 0.0:
            raise ValueError("n_modes >= 1, rho > 0 and factor > 0 are required")
        a, b = ((2.0 * math.pi * v) ** 2 / factor for v in (lo, hi))
        self.centre, self.half, self.n_modes, self.rho = 0.5 * (a + b), 0.5 * (b - a), int(n_modes), float(rho)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        most = int(ctx.physics.n_free) - 2
        while True:
            lam = eigenvalues(ctx, min(self.n_modes, most))
            y = (lam - self.centre).abs() / self.half
            far = self.centre + self.half * (float(y.detach().min()) + 1.0)
            if float(lam.detach()[-1]) >= far or self.n_modes >= most:
                return 1.0 + torch.logsumexp(-self.rho * y, dim=0) / self.rho
            self.n_modes = 2 * self.n_modes
