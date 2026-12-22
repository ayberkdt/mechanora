"""Preloaded bolted joints: stiffness, preload range, load sharing and margins of safety after NASA-STD-5020B, and the
bolt loads of a pattern.

Source read: NASA-STD-5020B, *Requirements for Threaded Fastening Systems in Spaceflight Hardware* (2021-08-06), up to
Section 4.4 (preload, ultimate, yield, separation, combined loading). Its Appendix A.10 (slip) was **not** read: the
slip margin here is derived below. Thread geometry is ISO 68-1 / ISO 898-1 and the pressure cone is the textbook frustum
(Shigley); both from memory, checked in the tests.

**Load sharing.** Bolt stiffness k_b and clamped-part stiffness k_c in parallel; an external load P_t that enters at the
fraction n of the grip changes the bolt load by n φ P_t, φ = k_b/(k_b + k_c)::

    P_tb = P_p + n φ P_t  until separation at P'_sep = P_p/(1 − n φ),   afterwards P_tb = P_t

**Preload range** (Γ torque-tension scatter, c tolerance on the torque)::

    P_p,max = c_max (1 + Γ) P_nom + P_ΔT,max
    P_p,min = c_min (1 − Γ) P_nom − P_relaxation − P_creep − P_ΔT,min        (separation-critical)
    P_p,min with Γ/√n_f instead of Γ                                        (slip; not separation-critical)

**Margins** (FF fitting factor, FS factor of safety)::

    ultimate    P_tu/(FF FS_u P_t) − 1  if the joint separates before rupture, else P'_tu/(FF FS_u P_t) − 1,
                P'_tu = (P_tu − P_p,max)/(n φ)
    yield       P'_ty/(FF FS_y P_t) − 1,  P'_ty = (P_ty − P_p,max)/(n φ)  (or P_ty after separation)
    separation  P_p,min/(FF FS_sep P_t) − 1
    combined    body in the shear plane  R_s^2.5 + (R_t + f_bu/F_tu)^1.5 ≤ 1,  threads  R_s^1.2 + (R_t + f_bu/F_tu)² ≤ 1
    slip        µ (P_p,min − FF FS P_t) ≥ FF FS P_s      →   µ P_p,min / (FF FS (P_s + µ P_t)) − 1

The slip line takes the whole tension off the clamping force ((1 − nφ) P_t ≤ P_t), so it is on the safe side.
Not covered: thread stripping, bolt fatigue, prying, gaskets, bending of the clamped parts, bolts that yield.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["COARSE_PITCH", "Thread", "Bolt", "Layer", "BoltedJoint", "Preload", "Factors", "frustum_stiffness",
           "torque_preload", "bolt_margins", "pattern_loads"]

COARSE_PITCH = {"M2": 0.4, "M2.5": 0.45, "M3": 0.5, "M4": 0.7, "M5": 0.8, "M6": 1.0, "M8": 1.25, "M10": 1.5,
                "M12": 1.75, "M14": 2.0, "M16": 2.0, "M20": 2.5, "M24": 3.0, "M30": 3.5}      # mm, ISO coarse series


@dataclass(frozen=True)
class Thread:
    """60° ISO metric thread; lengths in the unit of the model."""

    diameter: float
    pitch: float

    def __post_init__(self) -> None:
        if not 0 < 1.3 * self.pitch < self.diameter:
            raise ValueError("thread: 0 < 1.3 pitch < diameter is required")

    @classmethod
    def metric(cls, name: str, mm: float = 1.0) -> Thread:
        """``"M6"`` (coarse) or ``"M8x1"``; ``mm``: one millimetre in the model's length unit."""
        size, _, fine = name.strip().upper().partition("X")
        if not size.startswith("M") or (not fine and size not in COARSE_PITCH):
            raise ValueError(f"thread {name!r}: one of {', '.join(COARSE_PITCH)}, or with a pitch (M8x1)")
        return cls(float(size[1:]) * mm, (float(fine) if fine else COARSE_PITCH[size]) * mm)

    @property
    def stress_area(self) -> float:
        """π/4 ((d₂ + d₃)/2)² = π/4 (d − 0.9382 p)²."""
        H = 0.5 * math.sqrt(3.0) * self.pitch                                # d₂ = d − 3H/4, d₃ = d − 17H/12
        return 0.25 * math.pi * (self.diameter - 0.5 * (0.75 + 17.0 / 12.0) * H) ** 2

    @property
    def minor_area(self) -> float:
        """Area at the root of the external thread, d₃ = d − 17/12 H."""
        return 0.25 * math.pi * (self.diameter - 17.0 / 12.0 * 0.5 * math.sqrt(3.0) * self.pitch) ** 2

    @property
    def body_area(self) -> float:
        return 0.25 * math.pi * self.diameter ** 2


@dataclass(frozen=True)
class Bolt:
    """Fastener: thread, modulus and strengths (stress units of the model); ``alpha`` thermal expansion."""

    thread: Thread
    E: float
    Ftu: float
    Fty: float
    Fsu: float
    alpha: float = 0.0

    def __post_init__(self) -> None:
        if min(self.E, self.Ftu, self.Fty, self.Fsu) <= 0 or self.Fty > self.Ftu:
            raise ValueError("bolt: E, Ftu, Fty, Fsu > 0 and Fty <= Ftu are required")

    @property
    def tension_ultimate(self) -> float:
        return self.Ftu * self.thread.stress_area

    @property
    def tension_yield(self) -> float:
        return self.Fty * self.thread.stress_area

    def shear_ultimate(self, threads_in_shear: bool) -> float:
        return self.Fsu * (self.thread.minor_area if threads_in_shear else self.thread.body_area)


@dataclass(frozen=True)
class Layer:
    """One clamped part: thickness, modulus, thermal expansion."""

    thickness: float
    E: float
    alpha: float = 0.0

    def __post_init__(self) -> None:
        if not (self.thickness > 0 and self.E > 0):
            raise ValueError("layer: thickness > 0 and E > 0 are required")


@cite("budynas_nisbett_2015", note="stiffness of a hollow pressure cone; from memory, checked by integration")
def frustum_stiffness(E: float, hole: float, start: float, length: float, angle: float = 30.0) -> float:
    """Axial stiffness of a hollow cone frustum: bore ``hole``, outer diameter ``start`` at one end, half angle in
    degrees. ``angle`` 0: a tube."""
    t = math.tan(math.radians(angle))
    if not (0 < hole < start and length > 0 and 0 <= angle < 90):
        raise ValueError("0 < hole < start, length > 0 and 0 <= angle < 90 are required")
    end = start + 2.0 * length * t
    if t == 0.0:
        return E * 0.25 * math.pi * (start ** 2 - hole ** 2) / length
    return E * math.pi * hole * t / math.log((end - hole) * (start + hole) / ((end + hole) * (start - hole)))


@dataclass(frozen=True)
class BoltedJoint:
    """A bolt through a stack of layers (first layer under the head, last one under the nut or in a threaded part).

    ``bearing``: diameter under head and nut; ``hole``: clearance hole; ``shank``: unthreaded length inside the grip;
    ``outer``: outer diameter that limits the pressure cone (None = no limit); ``angle``: half angle of the cone.
    """

    bolt: Bolt
    layers: tuple[Layer, ...]
    bearing: float
    hole: float
    shank: float = 0.0
    outer: float | None = None
    angle: float = 30.0

    def __post_init__(self) -> None:
        if not self.layers:
            raise ValueError("a joint needs at least one layer")
        if not self.bolt.thread.diameter <= self.hole < self.bearing or not 0 <= self.shank <= self.grip:
            raise ValueError("bolt diameter <= hole < bearing diameter and 0 <= shank <= grip are required")
        if self.outer is not None and self.outer < self.bearing:
            raise ValueError("outer >= bearing diameter is required")

    @property
    def grip(self) -> float:
        return sum(v.thickness for v in self.layers)

    @property
    def bolt_stiffness(self) -> float:
        t = self.bolt.thread
        return self.bolt.E / (self.shank / t.body_area + (self.grip - self.shank) / t.stress_area)

    @property
    def clamped_stiffness(self) -> float:
        """Series of cone frusta from both ends to the middle of the grip, cut at every interface and at ``outer``."""
        L, tan = self.grip, math.tan(math.radians(self.angle))
        cuts = {0.0, L, 0.5 * L}
        z = 0.0
        for v in self.layers:
            z += v.thickness
            cuts.add(z)
        if self.outer is not None and tan > 0:
            s = 0.5 * (self.outer - self.bearing) / tan
            cuts |= {s, L - s} if s < 0.5 * L else set()
        pts, flex = sorted(cuts), 0.0
        for a, b in zip(pts[:-1], pts[1:], strict=True):
            if b - a <= 1e-14 * L:
                continue
            mid, top = 0.5 * (a + b), 0.0
            for v in self.layers:
                top += v.thickness
                if mid < top:
                    E = v.E
                    break
            near = min(a, L - b)                                       # distance of the small end from its bearing face
            start = self.bearing + 2.0 * near * tan
            if self.outer is not None and start >= self.outer * (1 - 1e-12):
                flex += 1.0 / frustum_stiffness(E, self.hole, self.outer, b - a, 0.0)
            else:
                flex += 1.0 / frustum_stiffness(E, self.hole, start, b - a, self.angle)
        return 1.0 / flex

    @property
    def load_factor(self) -> float:
        """φ = k_b / (k_b + k_c)."""
        return self.bolt_stiffness / (self.bolt_stiffness + self.clamped_stiffness)

    def thermal_preload(self, dT: float) -> float:
        """Change of the preload when the joint warms up uniformly by ``dT`` (positive when the parts grow more than the
        bolt)."""
        grow = sum(v.alpha * v.thickness for v in self.layers) - self.bolt.alpha * self.grip
        kb, kc = self.bolt_stiffness, self.clamped_stiffness
        return grow * dT * kb * kc / (kb + kc)


def torque_preload(torque: float, diameter: float, nut_factor: float) -> float:
    """P = T / (K d) with the nut factor K (strongly dependent on finish and lubrication: measure it)."""
    if not (torque >= 0 and diameter > 0 and nut_factor > 0):
        raise ValueError("torque >= 0, diameter > 0 and nut_factor > 0 are required")
    return torque / (nut_factor * diameter)


@dataclass(frozen=True)
class Preload:
    """Smallest and largest preload; ``slip`` the smallest one for a slip-critical joint of several fasteners."""

    minimum: float
    maximum: float
    slip: float

    @classmethod
    @cite("nasa_std5020b_2021", note="preload extremes, Sec. 4.3 as read; relaxation 5 % for all-metal joints")
    def from_nominal(cls, nominal: float, scatter: float, tolerance: tuple[float, float] = (1.0, 1.0),
                     relaxation: float = 0.05, creep: float = 0.0, thermal: tuple[float, float] = (0.0, 0.0),
                     fasteners: int = 1) -> Preload:
        """``scatter`` Γ (the standard gives 0.25 for lubricated and 0.35 for unlubricated torque control, 0.10 for bolt
        stretch); ``tolerance`` (c_min, c_max) on the applied torque; ``relaxation`` as a share of the minimum initial
        preload; ``thermal`` (loss, gain), both >= 0."""
        if not (nominal > 0 and 0 <= scatter < 1 and 0 < tolerance[0] <= tolerance[1] and 0 <= relaxation < 1
                and creep >= 0 and min(thermal) >= 0 and fasteners >= 1):
            raise ValueError("preload: nominal > 0, 0 <= scatter < 1, 0 < c_min <= c_max, 0 <= relaxation < 1, creep, "
                             "thermal >= 0 and fasteners >= 1 are required")

        def least(g: float) -> float:
            initial = tolerance[0] * (1.0 - g) * nominal
            return initial * (1.0 - relaxation) - creep - thermal[0]
        return cls(least(scatter), tolerance[1] * (1.0 + scatter) * nominal + thermal[1],
                   least(scatter / math.sqrt(fasteners)))


@dataclass(frozen=True)
class Factors:
    """Factors of safety on limit load. ``fitting``: at least 1.15 in NASA-STD-5020B."""

    ultimate: float
    yield_: float
    separation: float
    slip: float = 1.0
    fitting: float = 1.15

    def __post_init__(self) -> None:
        if min(self.ultimate, self.yield_, self.separation, self.slip, self.fitting) < 1.0:
            raise ValueError("factors of safety must be >= 1")


@cite("nasa_std5020b_2021", note="ultimate, yield, separation, combined loading, Sec. 4.4 as read; slip derived here")
def bolt_margins(joint: BoltedJoint, preload: Preload, tension: float, shear: float, factors: Factors, *,
                 load_plane: float = 1.0, friction: float | None = None, threads_in_shear: bool = True,
                 bending_stress: float = 0.0) -> dict[str, Any]:
    """Margins of safety of one bolt under the limit loads ``tension`` (external, ≤ 0 counts as 0) and ``shear``.

    ``load_plane`` n in (0, 1]: share of the grip between the planes where the load enters (1 = under head and nut, on
    the safe side). ``friction``: µ for the slip margin (None = the bolts carry the shear). A margin is None where the
    load is zero. ``combined`` = 1 − left side of the interaction formula: ≥ 0 is safe, but it is not a proportional
    reserve."""
    b, f = joint.bolt, factors
    Pt, Ps, nf = max(float(tension), 0.0), abs(float(shear)), load_plane * joint.load_factor
    if not 0 < load_plane <= 1:
        raise ValueError("0 < load_plane <= 1 is required")
    Ptu, Pty, hi, lo = b.tension_ultimate, b.tension_yield, preload.maximum, preload.minimum
    if hi >= Pty:
        raise ValueError(f"the largest preload {hi:.6g} reaches the yield load {Pty:.6g} of the bolt")
    sep = hi / (1.0 - nf)
    Pu, Py = ((P - hi) / nf for P in (Ptu, Pty))
    separates = sep < Pu
    Pu_ext, Py_ext = (Ptu if separates else Pu), (Pty if sep < Py else Py)
    out: dict[str, Any] = {"load_factor": joint.load_factor, "separates_before_rupture": bool(separates),
                           "bolt_load": max(hi + nf * Pt, Pt)}

    def margin(allowable: float, factor: float, load: float) -> float | None:
        return None if load == 0 else allowable / (f.fitting * factor * load) - 1.0
    out["ultimate"] = margin(Pu_ext, f.ultimate, Pt)
    out["yield"] = margin(Py_ext, f.yield_, Pt)
    out["separation"] = margin(max(lo, 0.0), f.separation, Pt)
    if friction is None:
        Rs = f.fitting * f.ultimate * Ps / b.shear_ultimate(threads_in_shear)
        Rt = f.fitting * f.ultimate * Pt / Pu_ext + f.fitting * f.ultimate * bending_stress / b.Ftu
        out["shear"] = margin(b.shear_ultimate(threads_in_shear), f.ultimate, Ps)
        side = Rs ** 1.2 + Rt ** 2 if threads_in_shear else Rs ** 2.5 + Rt ** 1.5
        out["combined"] = None if side == 0 else 1.0 - side
    else:
        if not 0 < friction < 1:
            raise ValueError("0 < friction < 1 is required")
        out["slip"] = margin(friction * max(preload.slip, 0.0), f.slip, Ps + friction * Pt) if Ps > 0 else None
    checks = [v for k, v in out.items() if k in ("ultimate", "yield", "separation", "shear", "combined", "slip")
              and v is not None]
    out["worst"] = min(checks) if checks else None
    return out


def pattern_loads(positions: Any, axis: Any, force: Any, moment: Any, point: Any = None) -> dict[str, np.ndarray]:
    """Loads of equal bolts that hold a rigid part: ``positions`` (n, 3), bolt ``axis``, resultant ``force`` and
    ``moment`` of the applied loads about ``point`` (None = the centroid of the bolts).

    Shear: elastic-centre method (the bolts share the force equally and the torsion in proportion to their distance from
    the centroid). Tension: linear over the pattern about its centroid. A part that heels about its edge or bends
    (prying) loads the bolts more than this. Returns
    ``tension`` (n,), ``shear`` (n,) and the shear vectors ``shear_vector`` (n, 3)."""
    X, a = np.atleast_2d(np.asarray(positions, float)), np.asarray(axis, float)
    F, M = np.asarray(force, float), np.asarray(moment, float)
    if X.ndim != 2 or X.shape[1] != 3 or a.shape != (3,) or F.shape != (3,) or M.shape != (3,) or not np.any(a):
        raise ValueError("positions (n, 3), axis (3,), force (3,) and moment (3,) are required")
    a = a / np.linalg.norm(a)
    c = X.mean(axis=0)
    if point is not None:
        M = M + np.cross(np.asarray(point, float) - c, F)
    n, r = len(X), X - c
    r = r - np.outer(r @ a, a)                                                   # positions in the joint plane
    N, T = float(F @ a), float(M @ a)
    V, Mb = F - N * a, M - T * a
    J = float((r ** 2).sum())
    if J <= 0 and max(abs(T), float(np.linalg.norm(Mb))) > 1e-12 * float(np.linalg.norm(moment)):
        raise ValueError("bolts at one point cannot carry a moment")
    shear = np.tile(V / n, (n, 1)) + (np.cross(T * a, r) / J if J > 0 else 0.0)
    # tension t_i = N/n + g · r_i with Σ r_i × (t_i a) = M_b
    I = np.einsum("ij,ik->jk", r, r)
    g = np.linalg.pinv(I, rcond=1e-10) @ np.cross(a, Mb)
    t = N / n + r @ g
    scale = float(np.linalg.norm(Mb) + np.linalg.norm(F) * np.abs(r).max())         # a moment at rounding level is none
    if np.linalg.norm(np.cross(r, t[:, None] * a).sum(axis=0) - Mb) > 1e-8 * scale:
        raise ValueError("a row of bolts cannot carry a moment about the line that joins them")
    return {"tension": t, "shear": np.linalg.norm(shear, axis=1), "shear_vector": shear}
