"""Progressive damage of the plies of a laminate in plane stress: what happens after the first ply failure.

:class:`LaminateDamage` follows the constitutive contract of :mod:`toporlogy.core.constitutive` (small strain,
``plane = "stress"``, physical units, rate independent). A point is a stack of layers with the same in-plane strain; its
stress is their average over the thickness, so bending is left out. Every layer has its own damage.

**One layer**, axes 1 (fibre) and 2. The complementary energy

    G = σ₁₁²/(2 m₁E₁) + σ₂₂²/(2 m₂E₂) − (ν₁₂/E₁) σ₁₁σ₂₂ + τ₁₂²/(2 m₆G₁₂) ,   ε = ∂G/∂σ ,

has three integrities m = 1 − d. m₁ is that of fibre tension or of fibre compression by the sign of σ₁₁, m₂ that of
matrix tension or compression by the sign of σ₂₂: a crack that closes carries again. The effective stresses are
σ̂₁₁ = σ₁₁/m₁ = E₁ε₁₁ + ν₁₂σ₂₂, σ̂₂₂ = σ₂₂/m₂ = E₂ε₂₂ + ν₂₁σ₁₁, τ̂₁₂ = G₁₂γ₁₂.

=====================  ==========================================================  =====================================
mode                   index φ (1 = initiation), of degree one in the stresses     damages
=====================  ==========================================================  =====================================
fibre tension          σ̂₁₁/X_t                                                    m₁ in tension, and m₆
fibre compression      kink band (below), or −σ̂₁₁/X_c with ``kinking=False``     m₁ in compression; −σ̂₁₁/X_c in
                                                                                   tension
matrix tension         √((σ̂₂₂/Y_t)² + (τ̂₁₂/S_L)²), σ̂₂₂ ≥ 0                       m₂ in tension, and m₆
matrix compression     Hashin with S_T, σ̂₂₂ < 0                                    m₂ in compression, in tension, and m₆
=====================  ==========================================================  =====================================

The matrix modes are those of :mod:`toporlogy.optimization.laminate_failure`; their cracks run along the fibres. Shear
damage has its own softening but no index of its own: the matrix modes drive it.

**Kink band.** Fibres that are misaligned by φ_c load the matrix between them. In the axes turned by φ_c

    φ = (|τ_m| + η σ_m)/S_L ,   τ_m = (σ₂₂ − σ̂₁₁) sin φ_c cos φ_c + |τ₁₂| cos 2φ_c ,
    σ_m = σ̂₁₁ sin² φ_c + σ₂₂ cos² φ_c − |τ₁₂| sin 2φ_c ,

for σ̂₁₁ < 0. φ_c follows from φ = 1 at σ₁₁ = −X_c alone: (S_L/X_c + η) t² − t + S_L/X_c = 0 for t = tan φ_c, the angle
of LaRC04 (:mod:`toporlogy.core.larc04`), here constant. σ₂₂ and τ₁₂ are the stresses that the damaged matrix still
carries: a ply full of transverse cracks still supports its fibres between them.

**History.** r_a = max(1, largest φ_a so far) for each mode, with the couplings of the table. Fibre tension also sees
−σ̂₁₁/X_c: a formed kink band has broken the fibres, a matrix that sheared off has not.

**Softening.** m(r) = exp(A (1 − r))/r. In uniaxial stress r = Eε/X, the stress is X exp(A (1 − r)) and the work to
failure per volume is X²/(2E) + X²/(EA). Set equal to G/ℓ, the energy per crack area over the width ℓ of the band,

    A = 2ℓX²/(2EG − ℓX²) ,   ℓ < 2EG/X² .

So the energy per crack area does not depend on the element. A matrix crack under tension and shear in the constant
ratio a² = (σ̂₂₂/Y_t)²/r², b² = 1 − a² takes a² G_mt + b² G_s, which lies between the two pure values by itself.

**Bands that are too wide.** Above 2EG/X² the element cannot take that little energy. ``wide="refuse"`` (default) says
so. ``wide="weaken"`` lowers the strength of the point to √(0.8 · 2EG/ℓ), which keeps the energy and gives up the
initiation; ``weakened`` counts the points. For the matrix there is a third way, ``spacing``: plies between others do
not crack once but many times, at a distance of about their own thickness, so the band of a matrix crack is no wider
than this distance.

**Dissipation.** D = Σ_a Y_a ḋ_a with Y = σ̂²/(2E) of the part that is loaded; no term can be negative, since r never
decreases. The step takes the mean of Y at its two ends, so the energy balance has the error of the trapezoidal rule.

**Tangent.** r and the effective stresses depend on each other through ν₁₂ and through the kink band; the fixed point
r = max(r_old, φ(ε, m(r))) is solved by Newton's method in the four r, and the same matrix gives the consistent
tangent. It is not symmetric.

**Viscosity.** With ``viscosity`` η > 0 the histories follow the indices with a delay, r = r_old + β (φ − r_old) with
β = Δt/(Δt + η) for the time step Δt of the request. It is a numerical means for events for which no equilibrium
exists (:meth:`~toporlogy.fem.mesh.history.HistoryProblem.follow`), not a measured property; the energy balance holds
with it, and ``overstress`` = max(φ/r) − 1 says how much more than its strength a point has carried.

**Left out:** nonlinear shear before failure, delamination between the layers, bending, rates. After Camanho, Maimí and
Dávila (2007) as far as the energy function and the idea of the crack band go; index functions, softening law, couplings
and tangent were derived here and are not theirs in detail.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.constitutive import (Kinematics, MaterialRequest, MaterialResponse, ReturnMappingFailure,
                                         require_step)
from toporlogy.core.material import OrthotropicStrength
from toporlogy.references import cite

__all__ = ["PLY_MODES", "DAMAGE_MODES", "PlyElasticity", "PlyToughness", "LaminateDamage", "widest_band",
           "matrix_friction", "transverse_shear_strength"]

PLY_MODES = ("fibre_tension", "fibre_compression", "matrix_tension", "matrix_compression")        # histories r
DAMAGE_MODES = (*PLY_MODES, "shear")                                                              # integrities m
_KAPPA, _REQUEST = 0.8, MaterialRequest()


@dataclass(frozen=True)
class PlyElasticity:
    """Plane-stress constants of a unidirectional ply."""

    E1: float
    E2: float
    G12: float
    nu12: float

    def __post_init__(self) -> None:
        if not (min(self.E1, self.E2, self.G12) > 0.0 and self.nu12 ** 2 * self.E2 < self.E1):
            raise ValueError("E1, E2, G12 > 0 and nu12² E2 < E1 are required")


@dataclass(frozen=True)
class PlyToughness:
    """Energies per crack area of the five modes, in the units of stress times length."""

    fibre_tension: float
    fibre_compression: float
    matrix_tension: float
    matrix_compression: float
    shear: float

    def __post_init__(self) -> None:
        if not all(float(getattr(self, k)) > 0.0 for k in DAMAGE_MODES):
            raise ValueError("the five fracture energies must be > 0")


def widest_band(E: float, G: float, X: float) -> float:
    """2EG/X²: the widest crack band for which the softening branch exists."""
    return 2.0 * E * G / X ** 2


def matrix_friction(strength: OrthotropicStrength, alpha0: float = 53.0) -> float:
    """η = −S_L cos 2α₀/(Y_c cos² α₀), the friction of LaRC04 for the fracture angle α₀ [degrees] of transverse
    compression."""
    a = strength.allowables()
    c = math.cos(math.radians(alpha0))
    return -a["S12"] * math.cos(math.radians(2.0 * alpha0)) / (a["Yc"] * c * c)


def transverse_shear_strength(Yc: float, alpha0: float = 53.0) -> float:
    """S_T of LaRC04 (Eq. 137) from the transverse compressive strength and the fracture angle [degrees]."""
    a = math.radians(alpha0)
    return Yc * math.cos(a) * (math.sin(a) + math.cos(a) / math.tan(2.0 * a))


def _integrity(r: np.ndarray, A: np.ndarray, floor: float) -> tuple[np.ndarray, np.ndarray]:
    """m(r) and its slope."""
    x = np.maximum(r, 1.0)
    m = np.exp(A * (1.0 - x)) / x
    soft = (r > 1.0) & (m > floor)
    return np.maximum(m, floor), np.where(soft, -m * (A + 1.0 / x), 0.0)


@cite("camanho_2007", note="energy function and crack band; the rest is derived here (module notes)")
class LaminateDamage:
    """The law of the module notes for ``layers`` = [(angle in degrees, share of the thickness), ...].

    ``strength``: one, or one per layer (in situ strengths of embedded plies); S23 is the S_T of the matrix compression.
    ``band``: the widths of the crack bands of every point and layer normal to the fibres (fibre modes) and along the
    transverse direction (matrix modes), array broadcast to (n, layers, 2) as
    :func:`toporlogy.fem.mesh.laminate_damage.band_widths` gives it. ``wide``, ``spacing``: module notes.
    ``friction``: η; default :func:`matrix_friction`. ``expansion`` (α₁, α₂) and ``cooling``: temperature change since
    the laminate was free of stress, constant. ``quality``: factor on the strengths of every point (n,), for a weak
    spot or a field of flaws; the energies stay. ``floor``: integrity that is never lost, for a solvable system."""

    name = "laminate_damage"
    kinematics = "small"
    conservative = False
    physical = True
    plane_stress = True
    state_fields = ("r", "force", "dissipated")

    def __init__(self, elastic: PlyElasticity, strength: OrthotropicStrength | Sequence[OrthotropicStrength],
                 toughness: PlyToughness, layers: Sequence[tuple[float, float]], band: Any, wide: str = "refuse",
                 spacing: float | None = None, kinking: bool = True, friction: float | None = None,
                 expansion: tuple[float, float] = (0.0, 0.0), cooling: float = 0.0, viscosity: float = 0.0,
                 quality: Any = 1.0, floor: float = 1e-6) -> None:
        if wide not in ("refuse", "weaken"):
            raise ValueError(f"wide: refuse | weaken, got {wide!r}")
        if not layers or any(not f > 0.0 for _, f in layers):
            raise ValueError("layers: at least one (angle, share of the thickness > 0)")
        if not 0.0 < floor < 1e-2:
            raise ValueError("0 < floor < 0.01 is required")
        if spacing is not None and not spacing > 0.0:
            raise ValueError("spacing > 0 is required")
        if not viscosity >= 0.0:
            raise ValueError("viscosity >= 0 is required")
        self.elastic, self.toughness, self.kinking, self.floor = elastic, toughness, bool(kinking), float(floor)
        self.viscosity = float(viscosity)
        self.angles = np.array([a for a, _ in layers], float)
        f = np.array([v for _, v in layers], float)
        self.share = f / f.sum()
        self.m = m = len(f)
        s = [strength] * m if isinstance(strength, OrthotropicStrength) else list(strength)
        if len(s) != m or not all(isinstance(v, OrthotropicStrength) for v in s):
            raise ValueError(f"strength: one OrthotropicStrength or one per layer ({m})")
        if any(v.S23 is None for v in s):
            raise ValueError("the matrix compression mode needs S23 (transverse_shear_strength gives that of LaRC04)")
        allow = [v.allowables() for v in s]
        w = np.asarray(band, float)
        if w.ndim > 3 or not (np.isfinite(w).all() and w.min() > 0.0):
            raise ValueError("band: positive widths, broadcastable to (points, layers, 2)")
        fine = np.asarray(quality, float).reshape(-1, 1)
        if not (np.isfinite(fine).all() and fine.min() > 0.0):
            raise ValueError("quality: a factor > 0 for every point")
        w = np.broadcast_to(w, np.broadcast_shapes(w.shape, (len(fine), m, 2))).copy()
        if spacing is not None:
            w[..., 1] = np.minimum(w[..., 1], spacing)
        self.band = w                                                                       # (n or 1, m, 2)
        E, G = elastic, toughness
        self.weakened: dict[str, int] = {}
        X = {k: np.array([a[q] for a in allow]) * np.broadcast_to(fine, w.shape[:2])
             for k, q in (("fibre_tension", "Xt"), ("fibre_compression", "Xc"), ("matrix_tension", "Yt"),
                          ("matrix_compression", "Yc"), ("shear", "S12"))}
        ST = np.array([a["S23"] for a in allow]) * np.broadcast_to(fine, w.shape[:2])
        self.A: dict[str, np.ndarray] = {}
        for k, stiff, col in (("fibre_tension", E.E1, 0), ("fibre_compression", E.E1, 0), ("matrix_tension", E.E2, 1),
                              ("matrix_compression", E.E2, 1), ("shear", E.G12, 1)):
            limit = 2.0 * stiff * getattr(G, k) / w[..., col]                                 # X² must stay below it
            weak = X[k] ** 2 > (_KAPPA if wide == "weaken" else 1.0) * limit * (1.0 - 1e-12)
            if weak.any():
                if wide == "refuse":
                    j = np.unravel_index(int(np.argmax(X[k] ** 2 / limit)), weak.shape)
                    raise ValueError(f"{k}: a crack band of {w[(*j, col)]:.4g} is wider than 2EG/X² = "
                                     f"{widest_band(stiff, getattr(G, k), float(X[k][j])):.4g} (layer {j[1]}): smaller "
                                     "elements, spacing= for matrix cracks, or wide='weaken'")
                new = np.where(weak, np.sqrt(_KAPPA * limit), X[k])
                if k == "matrix_compression":
                    ST = ST * new / X[k]
                X[k], self.weakened[k] = new, int(weak.sum())
            self.A[k] = 2.0 * X[k] ** 2 / (limit - X[k] ** 2)
        self.X, self.ST = X, ST
        self.eta = np.broadcast_to([matrix_friction(v) if friction is None else float(friction) for v in s],
                                   w.shape[:2]).copy()
        q = X["shear"] / X["fibre_compression"]
        disc = 1.0 - 4.0 * (q + self.eta) * q
        if kinking and (disc < 0.0).any():
            raise ValueError("kinking: no misalignment angle gives X_c, S12 or the friction is too large for it")
        t = (1.0 - np.sqrt(np.maximum(disc, 0.0))) / (2.0 * (q + self.eta))
        self.misalignment = np.arctan(t)
        # the stress σ₂₂ that a kink band sees rises as the fibres lose their load (Poisson); at fixed strain the index
        # must grow more slowly than the history, or the point has no answer after its initiation
        c, sn = np.cos(self.misalignment), np.sin(self.misalignment)
        feedback = (self.A["fibre_compression"] + 1.0) * E.nu12 * E.E2 / E.E1 * X["fibre_compression"] * \
            (sn * c + self.eta * c * c) / X["shear"]
        if kinking and feedback.max() >= 1.0:
            raise ValueError("kinking: with this crack band and shear strength the kink band has no stable path at "
                             "a fixed strain; smaller elements, or kinking=False")
        a1, a2 = expansion
        self.free = np.array([a1 * cooling, a2 * cooling, 0.0])                              # stress-free ply strain
        c, sn = np.cos(np.deg2rad(self.angles)), np.sin(np.deg2rad(self.angles))
        self.T = np.stack([np.stack([c * c, sn * sn, c * sn], -1), np.stack([sn * sn, c * c, -c * sn], -1),
                           np.stack([-2 * c * sn, 2 * c * sn, c * c - sn * sn], -1)], -2)        # (m, 3, 3)

    # ------------------------------------------------------------------------------------------ contract
    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        if self.band.shape[0] not in (1, n):
            raise ValueError(f"the crack bands are given for {self.band.shape[0]} points, the model has {n}")
        return {"r": np.ones((n, self.m, 4)), "force": np.zeros((n, self.m, 5)), "dissipated": np.zeros((n, self.m, 5))}

    def evaluate(self, kin: Kinematics, params: Mapping[str, Any] | None, committed: Mapping[str, np.ndarray],
                 request: MaterialRequest = _REQUEST) -> MaterialResponse:
        if kin.measure != "small" or kin.plane != "stress":
            raise ValueError("LaminateDamage: small strains and plane stress only")
        H = kin.grad
        eps = np.stack([H[:, 0, 0], H[:, 1, 1], H[:, 0, 1] + H[:, 1, 0]], -1)
        e = np.einsum("kij,nj->nki", self.T, eps) - self.free                                 # (n, m, 3)
        beta = 1.0
        if self.viscosity > 0.0:
            dt = require_step(self, request).dt
            beta = dt / (dt + self.viscosity)
        s, C, r, m, force, over = self._plies(e, committed["r"], beta)
        stress = np.einsum("k,kji,nkj->ni", self.share, self.T, s)
        tangent = np.einsum("k,kji,nkjl,klp->nip", self.share, self.T, C, self.T, optimize=True)
        old = self._integrities(committed["r"])
        step = 0.5 * (committed["force"] + force) * np.maximum(old - m, 0.0)                    # Y Δd ≥ 0
        energy = 0.5 * np.einsum("k,nkj,nkj->n", self.share, s, e)
        diag = {f"damage_{k}": 1.0 - m[..., i].min(axis=1) for i, k in enumerate(DAMAGE_MODES)}
        diag["overstress"] = over.max(axis=1)
        return MaterialResponse(stress, tangent, energy,
                                {"r": r, "force": force, "dissipated": committed["dissipated"] + step},
                                np.einsum("k,nka->n", self.share, step), diag)

    def _integrities(self, r: np.ndarray) -> np.ndarray:
        """(n, m, 5) of the modes :data:`DAMAGE_MODES`; shear includes the broken fibres."""
        A = {k: np.broadcast_to(v, r.shape[:2]) for k, v in self.A.items()}
        m = [_integrity(r[..., i], A[k], self.floor)[0] for i, k in enumerate(PLY_MODES)]
        ms = _integrity(r[..., 2], A["shear"], self.floor)[0]
        return np.stack([*m, np.maximum(ms * m[0], self.floor)], -1)

    # ------------------------------------------------------------------------------------------ the layers
    def _plies(self, e: np.ndarray, r0: np.ndarray, beta: float = 1.0) -> tuple[np.ndarray, ...]:
        """Stress (n, m, 3), tangent (n, m, 3, 3), r (n, m, 4), integrities and thermodynamic forces (n, m, 5) and the
        overstress (n, m) for the ply strains ``e`` (n, m, 3)."""
        E = self.elastic
        n, m = e.shape[:2]
        q = E.nu12 ** 2 * E.E2 / E.E1
        nu21 = E.nu12 * E.E2 / E.E1
        s = np.empty((n, m, 3))
        C = np.zeros((n, m, 3, 3))
        full = {k: np.broadcast_to(v, (n, m)) for k, v in
                (*((f"X_{k}", v) for k, v in self.X.items()), *((f"A_{k}", v) for k, v in self.A.items()),
                 ("ST", self.ST), ("eta", self.eta), ("phi", self.misalignment))}
        # undamaged law first; only the points that are or become damaged go through the rest
        C0 = np.array([[E.E1, E.nu12 * E.E2, 0], [E.nu12 * E.E2, E.E2, 0], [0, 0, (1 - q) * E.G12]]) / (1 - q)
        s[:] = e @ C0
        C[:] = C0
        r = r0.copy()
        force = self._forces(s[..., 0], s[..., 1], s[..., 2])
        first = self._indices(s[..., 0], s[..., 1], s[..., 2], s[..., 1], s[..., 2], full)[0]
        on, over = ((r0 > 1.0) | (first > 1.0)).any(-1), np.zeros((n, m))
        if on.any():
            p = {k: v[on] for k, v in full.items()}
            s[on], C[on], r[on], hat, over[on] = self._damaged(e[on], r0[on], p, q, nu21, beta)
            force[on] = self._forces(*hat)
        return s, C, r, self._integrities(r), force, over

    def _forces(self, h1: np.ndarray, h2: np.ndarray, ht: np.ndarray) -> np.ndarray:
        E = self.elastic
        return np.stack([np.maximum(h1, 0) ** 2 / (2 * E.E1), np.minimum(h1, 0) ** 2 / (2 * E.E1),
                         np.maximum(h2, 0) ** 2 / (2 * E.E2), np.minimum(h2, 0) ** 2 / (2 * E.E2),
                         ht ** 2 / (2 * E.G12)], -1)

    def _indices(self, h1: np.ndarray, h2: np.ndarray, ht: np.ndarray, s2: np.ndarray, s6: np.ndarray,
                 p: Mapping[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        """φ (N, 4) and ∂φ/∂[σ̂₁₁, σ̂₂₂, τ̂₁₂, σ₂₂, τ₁₂] (N, 4, 5) of the modes, with the couplings of the module notes."""
        shape = np.shape(h1)
        f, d = np.zeros((*shape, 4)), np.zeros((*shape, 4, 5))
        Xt, Xc = p["X_fibre_tension"], p["X_fibre_compression"]
        Yt, Yc, SL, ST = p["X_matrix_tension"], p["X_matrix_compression"], p["X_shear"], p["ST"]
        pull = h1 >= 0.0
        f[..., 0] = np.where(pull, h1 / Xt, -h1 / Xc)
        d[..., 0, 0] = np.where(pull, 1.0 / Xt, -1.0 / Xc)
        if self.kinking:
            c, s = np.cos(p["phi"]), np.sin(p["phi"])
            sg, a6 = np.where(s6 >= 0.0, 1.0, -1.0), np.abs(s6)
            tm = (s2 - h1) * s * c + a6 * (c * c - s * s)
            sm = h1 * s * s + s2 * c * c - 2.0 * a6 * s * c
            st, eta = np.where(tm >= 0.0, 1.0, -1.0), p["eta"]
            v = (np.abs(tm) + eta * sm) / SL
            on = ~pull & (v > 0.0)
            f[..., 1] = np.where(on, v, 0.0)
            d[..., 1, 0] = np.where(on, (-st * s * c + eta * s * s) / SL, 0.0)
            d[..., 1, 3] = np.where(on, (st * s * c + eta * c * c) / SL, 0.0)
            d[..., 1, 4] = np.where(on, sg * (st * (c * c - s * s) - 2.0 * eta * s * c) / SL, 0.0)
        else:
            f[..., 1], d[..., 1, 0] = np.where(pull, 0.0, -h1 / Xc), np.where(pull, 0.0, -1.0 / Xc)
        # matrix: φ = ½ (b + √(b² + 4a)), a quadratic and b linear in the stresses
        open_ = h2 >= 0.0
        Y2 = np.where(open_, Yt, 2.0 * ST)
        lin = np.where(open_, 0.0, ((Yc / (2.0 * ST)) ** 2 - 1.0) / Yc)
        a, b = (h2 / Y2) ** 2 + (ht / SL) ** 2, lin * h2
        root = np.sqrt(b * b + 4.0 * a)
        safe = np.where(root > 0.0, root, 1.0)
        v = 0.5 * (b + root)
        d2 = 0.5 * (lin + (b * lin + 4.0 * h2 / Y2 ** 2) / safe)
        d6 = 2.0 * ht / SL ** 2 / safe
        f[..., 2], d[..., 2, 1], d[..., 2, 2] = v, d2, d6
        for part, x in ((f[..., 3], v), (d[..., 3, 1], d2), (d[..., 3, 2], d6)):
            part[...] = np.where(open_, 0.0, x)
        return f, d

    def _damaged(self, e: np.ndarray, r0: np.ndarray, p: Mapping[str, np.ndarray], q: float, nu21: float, beta: float
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray, tuple[np.ndarray, np.ndarray, np.ndarray], np.ndarray]:
        """The same for N single layers: Newton on r = max(r₀, r₀ + β (φ(ε, m(r)) − r₀))."""
        E, N = self.elastic, len(e)
        a1, a2, ht = E.E1 * e[:, 0], E.E2 * e[:, 1], E.G12 * e[:, 2]
        eye, r = np.eye(4), r0.copy()
        pos1, pos2 = a1 + E.nu12 * a2 >= 0.0, a2 + nu21 * a1 >= 0.0
        for it in range(41):
            mk, dk = zip(*(_integrity(r[:, i], p[f"A_{k}"], self.floor) for i, k in enumerate(PLY_MODES)), strict=True)
            ms, ds = _integrity(r[:, 2], p["A_shear"], self.floor)
            for _ in range(3):                                                      # signs: at most two changes
                m1 = np.where(pos1, mk[0], mk[1])
                pos2 = a2 + nu21 * m1 * a1 >= 0.0
                m2 = np.where(pos2, mk[2], mk[3])
                pos1 = a1 + E.nu12 * m2 * a2 >= 0.0
            m1 = np.where(pos1, mk[0], mk[1])
            m6 = np.maximum(ms * mk[0], self.floor)
            D = 1.0 - q * m1 * m2
            h1, h2 = (a1 + E.nu12 * m2 * a2) / D, (a2 + nu21 * m1 * a1) / D
            s2, s6 = m2 * h2, m6 * ht
            phi, dphi = self._indices(h1, h2, ht, s2, s6, p)
            load = phi > r0
            F = np.where(load, r0 + beta * (phi - r0), r0) - r
            dm = np.zeros((N, 3, 4))                                                # of [m1, m2, m6] by r
            dm[:, 0, 0], dm[:, 0, 1] = np.where(pos1, dk[0], 0.0), np.where(pos1, 0.0, dk[1])
            dm[:, 1, 2], dm[:, 1, 3] = np.where(pos2, dk[2], 0.0), np.where(pos2, 0.0, dk[3])
            alive = ms * mk[0] > self.floor
            dm[:, 2, 0], dm[:, 2, 2] = np.where(alive, ms * dk[0], 0.0), np.where(alive, mk[0] * ds, 0.0)
            Xm = np.zeros((N, 5, 3))                                                # of [σ̂₁₁, σ̂₂₂, τ̂, σ₂₂, τ] by m
            Xm[:, 0, 0], Xm[:, 0, 1] = q * m2 * h1 / D, (E.nu12 * a2 + q * m1 * h1) / D
            Xm[:, 1, 0], Xm[:, 1, 1] = (nu21 * a1 + q * m2 * h2) / D, q * m1 * h2 / D
            Xm[:, 3, 0], Xm[:, 3, 1], Xm[:, 4, 2] = m2 * Xm[:, 1, 0], m2 * Xm[:, 1, 1] + h2, ht
            dphi = beta * dphi * load[:, :, None]
            J = eye - dphi @ Xm @ dm
            if it and np.abs(F).max() <= 1e-13 * max(1.0, float(r.max())):
                break
            if it == 40:
                raise ReturnMappingFailure(f"ply damage: the histories did not settle ({np.abs(F).max():.1e})")
            new = r + np.linalg.solve(J, F[:, :, None])[:, :, 0]
            r = np.maximum(np.where(np.isfinite(new), new, r + F), r0)
            r = np.where(load & (np.abs(new - r) >= 0.0), r, r0)
        Xe = np.zeros((N, 5, 3))                                                    # by the ply strain at fixed m
        Xe[:, 0, 0], Xe[:, 0, 1] = E.E1 / D, E.nu12 * m2 * E.E2 / D
        Xe[:, 1, 0], Xe[:, 1, 1], Xe[:, 2, 2] = nu21 * m1 * E.E1 / D, E.E2 / D, E.G12
        Xe[:, 3], Xe[:, 4, 2] = m2[:, None] * Xe[:, 1], m6 * E.G12
        dme = dm @ np.linalg.solve(J, dphi @ Xe)                                    # of m by the strain
        dX = Xe + Xm @ dme
        C = np.stack([m1[:, None] * dX[:, 0] + h1[:, None] * dme[:, 0], dX[:, 3], dX[:, 4]], 1)
        return np.stack([m1 * h1, s2, s6], -1), C, r, (h1, h2, ht), np.maximum(phi / r - 1.0, 0.0).max(-1)
