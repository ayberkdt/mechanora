"""Cohesive traction–separation law for interfaces (ASM Z1; preregistration
``docs/foundations/prereg/ASM_Z1_cohesive.md``).

An interface law, not a volume law: input separation δ = [δ_n, δ_s, δ_t] (n, 3) in m (δ_n > 0 opening), output
traction t (n, 3) in Pa, tangent ∂t/∂δ (n, 3, 3) in Pa/m, energy per area ψ and dissipation increment D in J/m². It
does not implement the volume contract of :mod:`toporlogy.core.constitutive` (no ``evaluate``); an interface element
(package Z2) is NOT provided.

:class:`CohesiveLaw` — bilinear law, one penalty stiffness K for the three directions (declared assumption: with a
common K the energy split of a proportional path is G_shear/(G_I + G_shear) = δ_sh²/λ² at every instant):

* effective separation λ = √(⟨δ_n⟩² + δ_s² + δ_t²) (compression does not drive damage), mode mix B = (δ_s² + δ_t²)/λ²;
* initiation, quadratic nominal traction (⟨t_n⟩/N)² + (t_s/S)² + (t_t/T)² = 1 with undamaged t = Kδ: along the current
  unit direction c = δ⁺/λ, λ₀ = 1/(K √((c_n/N)² + (c_s/S)² + (c_t/T)²));
* propagation, Benzeggagh–Kenane G_c = G_Ic + (G_IIc − G_Ic) B^η (G_IIIc = G_IIc assumed); linear softening in λ,
  λ_f = 2G_c/(K λ₀) > λ₀ required (checked for the pure modes at construction, for the mixed mode at onset);
* damage d = λ_f(κ − λ₀)/(κ(λ_f − λ₀)) for λ₀ < κ < λ_f, 1 beyond, capped at 1 − k (residual k, default 0: a fully
  separated interface carries no tension), κ = max λ since the onset step;
* tractions t_n = (1 − d)K⟨δ_n⟩ + K min(δ_n, 0) (frictionless closure: compression penalty, undamaged and not part of
  the fracture work), t_s,t = (1 − d)K δ_s,t.

**History rule for a changing mode mix.** ``history="frozen"``: λ₀, λ_f and B are frozen at the step where
damage starts (state ``lambda0``, ``lambdaf``, ``mode_mix0``) and used for the rest of the history. This keeps d
non-decreasing and D ≥ 0 on every path, and reproduces G_c(B) exactly on proportional paths; for non-proportional paths
the dissipated energy is NOT verified against a published variable-mode law (package Z05: declared, the diagnostic
``mode_mix_drift`` reports |B − B₀|). Pure modes I, II, III are recovered exactly (B = 0 → G_Ic, λ₀ = N/K; B = 1 →
G_IIc, λ₀ = S/K or T/K).

``history="current"`` (default): λ₀ and λ_f follow the mode mix of the current separation and the damage is the largest
value that any of them gave so far,

    d = max_τ min(1, λ_f(B)(λ − λ₀)/(λ(λ_f(B) − λ₀)))(τ) .

On a proportional path this is the law above. On any other, d cannot fall and D = Y Δd ≥ 0. The energy that a full
separation takes is ∫ G_c(B) dω with ω the share of the energy at the damage d, ω = dρ/(1 − d(1 − ρ)), ρ = λ₀/λ_f: a
mean of G_c over the mode mixes on the way, weighted with the energy spent there. ρ is the same for the pure modes when
S/N = √(G_IIc/G_Ic); this ratio is recommended. Between them the quadratic onset and the Benzeggagh–Kenane toughness
still differ in their dependence on B (ρ changes by up to 6 % for η = 2.25), and the weights with them.
``mode_mix_drift`` reports |B − B₀| as before. The threshold depends on the direction of δ as well as on its size, so
the tangent is not symmetric (``symmetric_tangent`` is False): solvers must not symmetrise it. It is symmetric where the
threshold is the same in all directions: equal strengths and toughnesses, or a normal tie with S = T. Derivation and
tests: ``docs/foundations/prereg/SD4_cohesive_mode_history.md``. A crack tip that is compressed and sheared before it
opens (mixed-mode bending) needs this rule; with the frozen one it keeps the toughness of pure shear, and the load for
crack growth comes out 54 % too high. The frozen rule was the default until 31 December 2026.

Normal tie (``normal_tie=True``, ASM Z11b; ``docs/foundations/prereg/ASM_Z11b_enf_tie.md``): the normal direction is
a linear frictionless tie, t_n = K δ_n in tension and compression, undamaged, and δ_n is left out of λ and B
(λ = √(δ_s² + δ_t²), B = 1), so damage is driven by shear alone. It models crack faces that stay closed (mode II
benchmarks such as the ENF) without the kink of the unilateral closure at δ_n = 0, which stalled Newton in ASM Z11 run 1
(faces at zero gap and zero pressure); it is valid only while the tie tension is negligible, which the caller must
check.

ψ = ½(1 − d)K λ² + ½K min(δ_n, 0)² (½K δ_n² with the normal tie), damage force Y = ½Kλ², D = Y(δ_{n+1})Δd ≥ 0
(backward Euler in d). Tangent: secant (1 − d)K on the opening/shear entries, K on the normal entry in compression
(always with the normal tie), minus K d'(κ) δ⁺⊗δ⁺/λ on loading (d' = λ₀λ_f/((λ_f − λ₀)κ²)); symmetric because K is
common; at λ = κ_n exactly the unloading (secant) side.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.core.constitutive import InadmissibleState
from toporlogy.core.validity import warn_unusual
from toporlogy.references import cite

__all__ = ["HISTORIES", "CohesiveLaw", "CohesiveUpdate"]

HISTORIES = ("current", "frozen")


@dataclass
class CohesiveUpdate:
    """Result of :meth:`CohesiveLaw.update`: traction (n, 3) [Pa], tangent (n, 3, 3) [Pa/m] or None, trial state,
    diagnostics, energy per area (n,) [J/m²], dissipation increment (n,) [J/m²]."""

    traction: np.ndarray
    tangent: np.ndarray | None
    trial_state: dict[str, np.ndarray]
    diagnostics: dict[str, np.ndarray] = field(default_factory=dict)
    energy: np.ndarray | None = None
    dissipation: np.ndarray | None = None


def _pos(name: str, v: Any) -> float:
    x = float(v)
    if not (math.isfinite(x) and x > 0.0):
        raise ValueError(f"CohesiveLaw: {name} must be finite and > 0, got {v!r}")
    return x


@cite("turon_2006", note="history=\"current\": the idea of a threshold that follows the mode mix; formulas derived "
                         "here, text not read")
class CohesiveLaw:
    """Bilinear mixed-mode cohesive law (module notes). ``penalty`` K [Pa/m]; strengths ``normal_strength`` N,
    ``shear_strength`` S, ``tear_strength`` T (default S) [Pa]; toughness ``G_Ic``, ``G_IIc`` [J/m²]; BK exponent
    ``eta`` > 0; ``residual_stiffness`` k ∈ [0, 1); ``normal_tie`` (default False; module notes, ASM Z11b);
    ``history``: ``"current"`` or ``"frozen"`` (module notes). State: ``kappa``, ``damage``, ``lambda0``, ``lambdaf``,
    ``mode_mix0`` (n,) (``lambda0`` = 0 before onset), with ``"current"`` also ``dissipated`` [J/m²]."""

    name = "cohesive_bilinear_bk"
    state_fields: tuple[str, ...] = ("kappa", "damage", "lambda0", "lambdaf", "mode_mix0")

    def __init__(self, penalty: float, normal_strength: float, shear_strength: float, G_Ic: float, G_IIc: float,
                 eta: float, tear_strength: float | None = None, residual_stiffness: float = 0.0,
                 normal_tie: bool = False, history: str = "current") -> None:
        if history not in HISTORIES:
            raise ValueError(f"CohesiveLaw: history must be one of {HISTORIES}, got {history!r}")
        self.history = history
        if history == "current":
            self.state_fields = (*self.state_fields, "dissipated")
        self.K = _pos("penalty", penalty)
        self.normal_tie = bool(normal_tie)
        self.N = _pos("normal_strength", normal_strength)
        self.S = _pos("shear_strength", shear_strength)
        self.T = self.S if tear_strength is None else _pos("tear_strength", tear_strength)
        self.GIc, self.GIIc = _pos("G_Ic", G_Ic), _pos("G_IIc", G_IIc)
        self.eta = _pos("eta", eta)
        self.k = float(residual_stiffness)
        if not (math.isfinite(self.k) and 0.0 <= self.k < 1.0):
            raise ValueError("CohesiveLaw: residual_stiffness must be in [0, 1)")
        for nm, s, g in (("mode I", self.N, self.GIc), ("mode II", self.S, self.GIIc), ("mode III", self.T, self.GIIc)):
            l0 = s / self.K
            if not 2.0 * g / s > l0:
                raise ValueError(f"CohesiveLaw: {nm} needs delta_f = 2Gc/strength > delta_0 = strength/K "
                                 f"({2.0 * g / s:.6g} <= {l0:.6g}); raise K or check Gc, strength")
        if self.GIIc < self.GIc:
            warn_unusual(self)

    @property
    def symmetric_tangent(self) -> bool:
        same = self.S == self.T and (self.normal_tie or (self.N == self.S and self.GIc == self.GIIc))
        return self.history == "frozen" or same

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        return {k: np.zeros(n) for k in self.state_fields}

    def toughness(self, B: np.ndarray) -> np.ndarray:
        """BK G_c(B), B = G_shear/(G_I + G_shear) ∈ [0, 1]."""
        return self.GIc + (self.GIIc - self.GIc) * np.asarray(B, float) ** self.eta

    def cumulative_dissipation(self, state: dict[str, np.ndarray]) -> np.ndarray:
        """Total dissipated energy per area (n,) [J/m²] of a state, exact for the frozen (λ₀, λ_f) since d depends on
        κ only: D(κ) = ∫ Y dd = ½Kλ₀λ_f (min(κ, κ_c) − λ₀)/(λ_f − λ₀), κ_c where d reaches the cap (= λ_f, D = G_c, for
        k = 0); 0 before onset. The per-step ``dissipation`` of :meth:`update` is the backward-Euler Y(δ_{n+1})Δd (first
        order in the step) and its sum differs from this on coarse steps (added after ASM Z3 run 1).
        ``history="current"``: the sum over the steps of this exact integral along the curve of the mode mix at the end
        of each step."""
        if self.history == "current":
            return np.array(state["dissipated"], float)
        l0 = np.asarray(state["lambda0"], float)
        lf = np.asarray(state["lambdaf"], float)
        kap = np.asarray(state["kappa"], float)
        out = np.zeros_like(kap)
        on = l0 > 0.0
        if on.any():
            cap = 1.0 - self.k
            kc = l0[on] * lf[on] / (lf[on] - cap * (lf[on] - l0[on]))
            out[on] = 0.5 * self.K * l0[on] * lf[on] * (np.minimum(kap[on], kc) - l0[on]) / (lf[on] - l0[on])
        return out

    def onset_separation(self, c: np.ndarray) -> np.ndarray:
        """λ₀ along unit directions c (n, 3) with c_n ≥ 0 (quadratic nominal-traction initiation)."""
        q = (c[:, 0] / self.N) ** 2 + (c[:, 1] / self.S) ** 2 + (c[:, 2] / self.T) ** 2
        return 1.0 / (self.K * np.sqrt(q))

    def secant(self, delta: np.ndarray, damage: np.ndarray) -> np.ndarray:
        """(n, 3, 3) [Pa/m]: the stiffness of the separations at hand with the damage held, traction = secant · δ."""
        dl, soft = np.asarray(delta, float), (1.0 - np.asarray(damage, float)) * self.K
        C = np.zeros((len(dl), 3, 3))
        C[:, 0, 0] = self.K if self.normal_tie else np.where(dl[:, 0] > 0.0, soft, self.K)
        C[:, 1, 1] = C[:, 2, 2] = soft
        return C

    def update(self, delta: np.ndarray, committed: dict[str, np.ndarray], request: Any = None) -> CohesiveUpdate:
        """Traction, tangent, trial state at separations ``delta`` (n, 3) from the committed state; ``request`` is
        accepted for symmetry with the volume laws (its ``tangent`` / ``energy`` flags are honoured if present)."""
        want_C = True if request is None else bool(getattr(request, "tangent", True))
        want_E = True if request is None else bool(getattr(request, "energy", True))
        dl = np.asarray(delta, float)
        if dl.ndim != 2 or dl.shape[1] != 3 or not np.all(np.isfinite(dl)):
            raise InadmissibleState(f"{self.name}: separations must be finite (n, 3)")
        if self.history == "current":
            return self._update_current(dl, committed, want_C, want_E)
        n = len(dl)
        kap_n = np.asarray(committed["kappa"], float).reshape(n)
        d_n = np.asarray(committed["damage"], float).reshape(n)
        l0_n = np.asarray(committed["lambda0"], float).reshape(n)
        lf_n = np.asarray(committed["lambdaf"], float).reshape(n)
        B0_n = np.asarray(committed["mode_mix0"], float).reshape(n)
        if not (np.all(np.isfinite(kap_n)) and np.all(kap_n >= 0) and np.all(d_n >= 0) and np.all(d_n <= 1 - self.k)
                and np.all((l0_n == 0) | (lf_n > l0_n))):
            raise InadmissibleState(f"{self.name}: inadmissible committed state")
        dp = dl.copy()
        dp[:, 0] = 0.0 if self.normal_tie else np.maximum(dl[:, 0], 0.0)
        lam = np.sqrt(np.einsum("ni,ni->n", dp, dp))
        with np.errstate(invalid="ignore", divide="ignore"):
            c = np.where(lam[:, None] > 0.0, dp / lam[:, None], 0.0)
            B = np.where(lam > 0.0, (dp[:, 1] ** 2 + dp[:, 2] ** 2) / lam ** 2, 0.0)
        started = l0_n > 0.0
        l0 = l0_n.copy()
        lf = lf_n.copy()
        B0 = B0_n.copy()
        fresh = ~started & (lam > 0.0)
        if fresh.any():
            l0c = self.onset_separation(c[fresh])
            onset = lam[fresh] > l0c
            idx = np.flatnonzero(fresh)[onset]
            if len(idx):
                l0s = l0c[onset]
                lfs = 2.0 * self.toughness(B[idx]) / (self.K * l0s)
                if np.any(lfs <= l0s):
                    raise InadmissibleState(f"{self.name}: mixed-mode lambda_f <= lambda_0 at onset (raise K)")
                l0[idx], lf[idx], B0[idx] = l0s, lfs, B[idx]
        kap = np.maximum(kap_n, lam)
        newly = (l0 > 0.0) & ~started
        kap[newly] = lam[newly]                                   # κ counts from the onset step
        active = l0 > 0.0
        d_raw = np.zeros(n)
        dd = np.zeros(n)
        if active.any():
            a = np.flatnonzero(active)
            ka, l0a, lfa = kap[a], l0[a], lf[a]
            soft = (ka > l0a) & (ka < lfa)
            with np.errstate(invalid="ignore", divide="ignore"):
                d_raw[a] = np.where(ka >= lfa, 1.0, np.where(soft, lfa * (ka - l0a) / (ka * (lfa - l0a)), 0.0))
                dd[a] = np.where(soft, l0a * lfa / ((lfa - l0a) * ka ** 2), 0.0)
        cap = 1.0 - self.k
        d = np.maximum(d_n, np.minimum(d_raw, cap))
        loading = active & (lam > kap_n) & (d > d_n) & (d_raw < cap)
        opening = dl[:, 0] > 0.0
        t = (1.0 - d)[:, None] * self.K * dp
        t[:, 0] += self.K * (dl[:, 0] if self.normal_tie else np.minimum(dl[:, 0], 0.0))
        C = None
        if want_C:
            C = np.zeros((n, 3, 3))
            C[:, 0, 0] = np.where(opening & (not self.normal_tie), (1.0 - d) * self.K, self.K)
            C[:, 1, 1] = C[:, 2, 2] = (1.0 - d) * self.K
            if loading.any():
                L = np.flatnonzero(loading)
                outer = dp[L][:, :, None] * dp[L][:, None, :]         # formed first: bitwise symmetric
                C[L] -= (self.K * dd[L] / lam[L])[:, None, None] * outer
        Y = 0.5 * self.K * lam ** 2
        closure = dl[:, 0] if self.normal_tie else np.minimum(dl[:, 0], 0.0)
        energy = (1.0 - d) * Y + 0.5 * self.K * closure ** 2 if want_E else None
        diss = Y * (d - d_n)
        diag = {"damage": d.copy(), "effective_separation": lam, "mode_mix": B, "loading": loading.astype(float),
                "mode_mix_drift": np.where(active, np.abs(B - B0), 0.0)}
        state = {"kappa": kap, "damage": d, "lambda0": l0, "lambdaf": lf, "mode_mix0": B0}
        return CohesiveUpdate(t, C, state, diag, energy, diss)

    # ------------------------------------------------------------------------------------------ history = "current"
    def _update_current(self, dl: np.ndarray, committed: dict[str, np.ndarray], want_C: bool,
                        want_E: bool) -> CohesiveUpdate:
        n, K, cap = len(dl), self.K, 1.0 - self.k
        old = {k: np.asarray(committed[k], float).reshape(n) for k in self.state_fields}
        d_n = old["damage"]
        if not (all(np.isfinite(v).all() for v in old.values()) and (d_n >= 0).all() and (d_n <= cap).all()):
            raise InadmissibleState(f"{self.name}: inadmissible committed state")
        dp = dl.copy()
        dp[:, 0] = 0.0 if self.normal_tie else np.maximum(dl[:, 0], 0.0)
        lam = np.sqrt(np.einsum("ni,ni->n", dp, dp))
        safe = np.where(lam > 0.0, lam, 1.0)
        B = np.where(lam > 0.0, (dp[:, 1] ** 2 + dp[:, 2] ** 2) / safe ** 2, 0.0)
        X2 = np.array([self.N, self.S, self.T]) ** 2
        s = np.sqrt((dp ** 2 / X2).sum(axis=1))                                       # ‖δ⁺/strength‖
        a = np.where(lam > 0.0, lam / (K * np.where(s > 0.0, s, 1.0)), np.inf)         # λ₀ of this direction
        Gc = self.toughness(B)
        f = np.where(lam > 0.0, 2.0 * Gc / (K * a), np.inf)                            # λ_f
        past = lam > a
        if (f[past] <= a[past]).any():
            raise InadmissibleState(f"{self.name}: mixed-mode lambda_f <= lambda_0 (raise K)")
        i = np.flatnonzero(past)
        trial = np.zeros(n)
        trial[i] = np.where(lam[i] >= f[i], 1.0, f[i] * (lam[i] - a[i]) / (lam[i] * (f[i] - a[i])))
        d = np.maximum(d_n, np.minimum(trial, cap))
        grows = d > d_n
        loading = grows & (trial < cap)
        t = (1.0 - d)[:, None] * K * dp
        t[:, 0] += K * (dl[:, 0] if self.normal_tie else np.minimum(dl[:, 0], 0.0))
        # energy of the step: exact along the curve of the present mode mix, from the damage d_n to d
        spent = np.zeros(n)
        g = np.flatnonzero(grows)
        ag, fg = a[g], f[g]
        at = [ag * fg / (fg - v[g] * (fg - ag)) for v in (d_n, d)]
        spent[g] = 0.5 * K * ag * fg * (at[1] - at[0]) / (fg - ag)
        C = None
        if want_C:
            C = np.zeros((n, 3, 3))
            C[:, 0, 0] = np.where((dl[:, 0] > 0.0) & (not self.normal_tie), (1.0 - d) * K, K)
            C[:, 1, 1] = C[:, 2, 2] = (1.0 - d) * K
            L = np.flatnonzero(loading)
            if L.size:
                x, la, al, fl, sl, Bl = dp[L], lam[L], a[L], f[L], s[L], B[L]
                dlam = x / la[:, None]
                da = x / (la * K * sl)[:, None] - (la / (K * sl ** 3))[:, None] * x / X2
                dB = -2.0 * Bl[:, None] * x / la[:, None] ** 2
                dB[:, 1:] += 2.0 * x[:, 1:] / la[:, None] ** 2
                slope = (self.GIIc - self.GIc) * self.eta * np.maximum(Bl, 1e-12) ** (self.eta - 1.0)
                df = (2.0 * slope / (K * al))[:, None] * dB - (fl / al)[:, None] * da
                w = fl - al
                dd = (al * fl / (w * la ** 2))[:, None] * dlam + (fl * (la - fl) / (la * w ** 2))[:, None] * da - \
                    (al * (la - al) / (la * w ** 2))[:, None] * df
                C[L] -= K * x[:, :, None] * dd[:, None, :]
        Y = 0.5 * K * lam ** 2
        closure = dl[:, 0] if self.normal_tie else np.minimum(dl[:, 0], 0.0)
        energy = (1.0 - d) * Y + 0.5 * K * closure ** 2 if want_E else None
        first = (old["lambda0"] == 0.0) & grows
        B0 = np.where(first, B, old["mode_mix0"])
        state = {"damage": d, "mode_mix0": B0, "dissipated": old["dissipated"] + spent}
        state.update({k: np.where(grows, v, old[k]) for k, v in (("kappa", lam), ("lambda0", a), ("lambdaf", f))})
        diag = {"damage": d.copy(), "effective_separation": lam, "mode_mix": B, "loading": loading.astype(float),
                "mode_mix_drift": np.where(d > 0.0, np.abs(B - B0), 0.0)}
        return CohesiveUpdate(t, C, state, diag, energy, spent)
