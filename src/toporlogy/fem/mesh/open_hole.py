"""Tensile strength of a laminate strip with a central circular hole (``docs/foundations/prereg/SB5_measured_data.md``).

The strength of a notched laminate falls with the size of the hole at the same stress concentration, because failure
needs a damaged zone of a certain length beside the hole. Five estimates of increasing content, all from the strength N
of the laminate without a hole:

========================  =======================================================================================
:func:`edge_strength`     failure when the edge of the hole reaches N: no size effect, a lower bound
:func:`point_strength`    failure when the stress at a fixed distance from the edge reaches N (Whitney and Nuismer
                          1974); the distance has to be calibrated on a notched test
:func:`flaw_strength`     two cracks of a fixed length at the hole edges, linear fracture mechanics (Waddoups,
                          Eisenmann and Kaminski 1971); the length has to be calibrated on a notched test
:class:`OpenHole`         a cohesive crack through the net section with the strength N and the toughness G of the
                          laminate; nothing is calibrated on a notched test
========================  =======================================================================================

**Toughness of a lay-up** (:func:`layup_toughness`). A crack plane normal to the load meets a ply whose fibres run at
the angle θ to the load.

* Its fibres may break in the crack plane. Breaking and pulling out the fibres costs the energy G_f per area normal to
  the fibres; a unit of crack area cuts cos θ of that. The ply then contributes G_f cos θ.
* Or the ply splits along its fibres and comes out of the crack without breaking them, which only costs matrix energy,
  between opening and sliding. That needs delamination from the neighbouring plies.

The two give a high and a low value per lay-up, and which one applies is a question of the failure mode: a clean break
through all plies (thin plies, large holes) or pull-out and delamination (thick or blocked plies, small holes). The
cosine is a geometric argument, not a measured law.

**The cohesive crack.** A quarter of the strip is linear elastic and its stiffness is condensed onto the opening of the
ligament once; for each pair (N, G) the opening of the hole edge is then increased step by step and the remote
displacement solved for, so a snap-back does not end the calculation. The bilinear law is that of
:class:`~toporlogy.core.cohesive.CohesiveLaw`.

**Limits.** One straight crack normal to the load; no splitting along the load, no delamination, no free-edge effect;
plane stress, smeared stiffness; tension only. The strength N and the toughness belong to a lay-up and a ply thickness.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.references import cite

__all__ = ["OpenHole", "OpenHoleResult", "calibrate_flaw", "calibrate_point", "edge_strength", "flaw_strength",
           "layup_toughness", "point_strength", "strip_concentration", "strip_mesh"]


# ------------------------------------------------------------------------------------------------ closed forms
@cite("howland_1930", note="stress concentration of a strip with a central hole, as fitted in Peterson's handbook; "
      "memory, not confirmed")
def strip_concentration(ratio: float, plate: float = 3.0) -> float:
    """Largest stress at the hole over the remote (gross) stress of a strip with d/w = ``ratio``; for a laminate whose
    infinite plate has the factor ``plate`` (3 when quasi-isotropic), the isotropic strip scaled by plate/3."""
    if not 0.0 <= ratio < 1.0:
        raise ValueError(f"strip_concentration: 0 <= d/w < 1 is required, got {ratio!r}")
    return plate / 3.0 * (3.0 - 3.14 * ratio + 3.667 * ratio ** 2 - 1.527 * ratio ** 3) / (1.0 - ratio)


def edge_strength(strength: float, diameter: float, width: float, plate: float = 3.0) -> float:
    """Remote stress at which the edge of the hole reaches ``strength``."""
    return strength / strip_concentration(diameter / width, plate)


def _ahead(distance: float, diameter: float, width: float, plate: float) -> float:
    """Stress over remote stress at ``distance`` from the hole edge: field of an infinite orthotropic plate (Konish and
    Whitney's polynomial), scaled to the strip."""
    q = 0.5 * diameter / (0.5 * diameter + distance)
    field_ = 0.5 * (2.0 + q ** 2 + 3.0 * q ** 4 - (plate - 3.0) * (5.0 * q ** 6 - 7.0 * q ** 8))
    return field_ * strip_concentration(diameter / width, plate) / plate


@cite("whitney_nuismer_1974", note="point-stress criterion; memory, not confirmed")
def point_strength(strength: float, diameter: float, width: float, distance: float, plate: float = 3.0) -> float:
    """Remote stress at which the stress at ``distance`` from the hole edge reaches ``strength``."""
    return strength / _ahead(distance, diameter, width, plate)


@cite("waddoups_1971", note="inherent flaw; the factor of two cracks at a hole is the handbook fit 0.5 (3 - s) (1 + "
      "1.243 (1 - s)^3) with s = a/(R + a); memory, not confirmed, limits checked in the tests")
def flaw_strength(strength: float, diameter: float, width: float, flaw: float) -> float:
    """Remote stress at which two cracks of length ``flaw`` at the hole edges reach the stress intensity at which a
    crack of this length breaks the laminate without a hole (quasi-isotropic laminate)."""
    s = flaw / (0.5 * diameter + flaw)
    f = 0.5 * (3.0 - s) * (1.0 + 1.243 * (1.0 - s) ** 3)
    return strength / (f * strip_concentration(diameter / width) / 3.0)


def _calibrate(predict: Any, measured: float, longest: float) -> float:
    lo, hi = 0.0, longest
    if not predict(lo) < measured < predict(hi):
        raise ValueError(f"no length between 0 and {longest:g} m gives the strength {measured:g} Pa")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if predict(mid) < measured else (lo, mid)
    return 0.5 * (lo + hi)


def calibrate_point(strength: float, diameter: float, width: float, measured: float, plate: float = 3.0) -> float:
    """Distance of :func:`point_strength` from one notched test."""
    return _calibrate(lambda a: point_strength(strength, diameter, width, a, plate), measured, 5.0 * diameter)


def calibrate_flaw(strength: float, diameter: float, width: float, measured: float) -> float:
    """Flaw length of :func:`flaw_strength` from one notched test."""
    return _calibrate(lambda a: flaw_strength(strength, diameter, width, a), measured, 5.0 * diameter)


def layup_toughness(angles_deg: Sequence[float], fibre: float, opening: float, sliding: float) -> tuple[float, float]:
    """(low, high) energy per crack area [J/m²] of a laminate of equal plies at ``angles_deg`` to the load (module
    notes): ``fibre`` G_f of fibre breakage per area normal to the fibres, ``opening`` and ``sliding`` the matrix
    energies of modes I and II. Low: only plies within 15° of the load break their fibres, the others open (within 15°
    of the crack plane) or slide along the fibres. High: every ply breaks its fibres, G_f |cos θ|, on top of that."""
    low = high = 0.0
    for a in angles_deg:
        t = math.radians(((float(a) + 90.0) % 180.0) - 90.0)
        c = abs(math.cos(t))
        if c >= math.cos(math.radians(15.0)):
            low, high = low + fibre, high + fibre
            continue
        matrix = opening if c <= math.sin(math.radians(15.0)) else sliding
        low += matrix
        high += matrix + fibre * (c if c > math.sin(math.radians(15.0)) else 0.0)
    n = len(angles_deg)
    if not n:
        raise ValueError("layup_toughness: a lay-up is needed")
    return low / n, high / n


# ------------------------------------------------------------------------------------------------ cohesive crack
def strip_mesh(diameter: float, width: float, length: float, first: float, growth: float = 1.05,
               around: int = 28, height: float | None = None) -> tuple[Mesh, np.ndarray]:
    """Quarter of a strip (x across, y along the load; hole at the origin): Q4 cells that grow by ``growth`` from the
    size ``first`` at the hole edge, ``around`` cells along the quarter circle. ``height``: the row of cells above the
    ligament has this height everywhere, for a crack band of constant width; ``around`` counts the cells above it. The
    mesh and the nodes of the ligament y = 0 from the hole edge to the strip edge."""
    a, W, H = 0.5 * diameter, 0.5 * width, 0.5 * length
    if not (0.0 < a < W and H >= 1.2 * W * (1.0 - 1e-12) and 0.0 < first < W - a and growth >= 1.0):
        raise ValueError("strip_mesh: 0 < d < w, length >= 1.2 w, a first cell smaller than the ligament and growth "
                         ">= 1 are required")
    if around < 4 or around % 2:
        raise ValueError("strip_mesh: an even number of at least 4 cells around the quarter circle is required")
    if height is not None and not 0.0 < height < 0.95 * a:
        raise ValueError("strip_mesh: 0 < height < 0.95 times the radius of the hole is required")
    r, s = [0.0], first
    while r[-1] < W - a:
        r.append(r[-1] + s)
        s = min(s * growth, W / 12.0)
    t = np.array(r) / r[-1]
    nr, m = len(t), around // 2
    i = np.arange(around + 1)
    outer = np.stack([np.where(i <= m, W, W * (1.0 - (i - m) / m)), np.where(i <= m, W * i / m, W)], axis=1)
    th = 0.5 * math.pi * i / around
    if height is not None:                                                # one more row, straight along the ligament
        th = np.concatenate([[0.0], math.asin(height / a) + (0.5 * math.pi - math.asin(height / a)) * i / around])
        side = height + (W - height) * np.arange(m + 1) / m
        outer = np.concatenate([[[W, 0.0]], np.stack([np.full(m + 1, W), side], 1), outer[m + 1:]])
        around, m = around + 1, m + 1
    inner = a * np.stack([np.cos(th), np.sin(th)], axis=1)
    inner[-1, 0] = 0.0
    X = (inner[:, None] + t[None, :, None] * (outer - inner)[:, None]).reshape(-1, 2)
    idx = np.arange((around + 1) * nr).reshape(around + 1, nr)
    cells = np.stack([idx[:-1, :-1], idx[:-1, 1:], idx[1:, 1:], idx[1:, :-1]], axis=-1).reshape(-1, 4)
    row = idx[m:, -1]
    points, blocks = [X], [cells]
    n = len(X)
    rows = max(1, round((H - W) / (W / 10.0)))
    for y in W + (H - W) * np.arange(1, rows + 1) / rows:
        new = np.arange(n, n + len(row))
        points.append(np.stack([X[idx[m:, -1], 0], np.full(len(row), y)], axis=1))
        blocks.append(np.stack([row[:-1], row[1:], new[1:], new[:-1]], axis=1)[:, ::-1])
        row, n = new, n + len(row)
    return Mesh(np.vstack(points), np.vstack(blocks), "Q4"), idx[0]


@dataclass(frozen=True, eq=False)
class OpenHoleResult:
    """``strength``: largest remote stress [Pa]; the path: ``opening`` of the hole edge [m], remote ``stress`` [Pa] and
    ``displacement`` of the strip end [m]; ``zone`` [m]: length with 0 < damage < 1 at the largest stress, and ``cells``
    in it; ``complete``: the stress fell by the asked share after the peak."""

    strength: float
    opening: np.ndarray = field(repr=False)
    stress: np.ndarray = field(repr=False)
    displacement: np.ndarray = field(repr=False)
    zone: float
    cells: int
    complete: bool


class OpenHole:
    """Strip with a central hole, elastic apart from its ligament (module notes). ``stiffness`` (3, 3) in-plane
    [Pa] in the order [xx, yy, xy] with **x along the load**, as ``Laminate.A / Laminate.thickness`` for plies whose
    angles are measured from the load; no coupling of extension and shear. ``length``: default twice the width;
    ``first``: size of the cells at the hole edge, default a 120th of the diameter but not more than 0.1 mm."""

    def __init__(self, stiffness: np.ndarray, diameter: float, width: float, length: float | None = None,
                 first: float | None = None, growth: float = 1.05, around: int = 28) -> None:
        A = np.asarray(stiffness, float)
        if A.shape != (3, 3) or max(abs(A[0, 2]), abs(A[1, 2])) > 1e-9 * A[0, 0]:
            raise ValueError("OpenHole: a (3, 3) in-plane stiffness without coupling of extension and shear is needed")
        self.diameter, self.width = float(diameter), float(width)
        self.length = 2.0 * self.width if length is None else float(length)
        h = min(self.diameter / 120.0, 1e-4) if first is None else float(first)
        self.mesh, nodes = strip_mesh(self.diameter, self.width, self.length, h, growth, around)
        D = np.array([[A[1, 1], A[0, 1], 0.0], [A[0, 1], A[0, 0], 0.0], [0.0, 0.0, A[2, 2]]])       # load along y
        self.modulus = float(1.0 / np.linalg.inv(D)[1, 1])
        P = self.mesh.points
        K = ElasticProblem(self.mesh, D).K.tocsr()
        W, H = 0.5 * self.width, 0.5 * self.length
        top = np.flatnonzero(np.abs(P[:, 1] - H) < 1e-9 * H)
        side = np.flatnonzero(np.abs(P[:, 0]) < 1e-12 * W)
        lig, end = 2 * nodes + 1, 2 * top + 1
        known = np.concatenate([2 * side, end, lig])
        inner = np.setdiff1d(np.arange(K.shape[0]), known)
        n = len(lig)
        # columns: unit displacement of every ligament node, then of the strip end
        U = np.zeros((K.shape[0], n + 1))
        U[lig, np.arange(n)] = 1.0
        U[end, n] = 1.0
        from scipy.sparse.linalg import splu
        lu = splu(K[inner][:, inner].tocsc())
        U[inner] = -lu.solve(np.asarray(K[inner] @ U))
        R = np.asarray(K @ U)
        self.S, self.g = R[lig][:, :n], -R[lig][:, n]                         # force on the nodes = S u − g u_end
        self.S = 0.5 * (self.S + self.S.T)
        self.top_u, self.top_end = R[end][:, :n].sum(axis=0), float(R[end][:, n].sum())
        self.x = P[nodes, 0]
        q = rule("line", 2)
        size = np.diff(self.x)
        s = 0.5 * (q.points.reshape(-1) + 1.0)
        self._N = np.stack([1.0 - s, s], axis=1)                                                      # (nq, 2)
        self._w = 0.5 * size[:, None] * q.weights[None, :]                                           # (cells, nq)
        self._pairs = np.stack([np.arange(n - 1), np.arange(1, n)], axis=1)

    def edge_concentration(self) -> float:
        """Stress at the hole edge over the remote stress, with the ligament closed: a parabola through the nodal
        tractions of the four nodes behind the corner node, whose own traction carries the error of the curved edge."""
        size = np.diff(self.x)
        t = self.g[1:5] / (0.5 * (size[:4] + size[1:5]))
        edge = np.polyval(np.polyfit(self.x[1:5] - self.x[0], t, 2), 0.0)
        return float(edge / (self.g.sum() / (0.5 * self.width)))

    def _cohesive(self, law: CohesiveLaw, u: np.ndarray, state: dict[str, np.ndarray]
                  ) -> tuple[np.ndarray, np.ndarray, Any]:
        """Nodal forces and tangent of the cohesive tractions for the displacement u of one crack face."""
        ue = u[self._pairs]                                                                             # (cells, 2)
        d = np.zeros((self._w.size, 3))
        d[:, 0] = 2.0 * (ue @ self._N.T).reshape(-1)
        r = law.update(d, state)
        n = len(u)
        t = self._w * r.traction[:, 0].reshape(self._w.shape)
        f, K = np.zeros(n), np.zeros((n, n))
        np.add.at(f, self._pairs, t @ self._N)
        assert r.tangent is not None
        k = 2.0 * self._w * r.tangent[:, 0, 0].reshape(self._w.shape)
        ke = np.einsum("cq,qi,qj->cij", k, self._N, self._N)
        np.add.at(K, (self._pairs[:, :, None], self._pairs[:, None, :]), ke)
        return f, K, r

    def _equilibrium(self, law: CohesiveLaw, u: np.ndarray, end: float, target: float, state: dict[str, np.ndarray],
                     tol: float) -> tuple[np.ndarray, float, np.ndarray, Any] | None:
        """Newton for the ligament and the strip end at the prescribed displacement ``target`` of the crack face at the
        hole edge; None when it does not converge."""
        for it in range(40):
            f, C, r = self._cohesive(law, u, state)
            res = self.S @ u - self.g * end + f
            scale = max(float(np.abs(f).max()), float(np.abs(self.g * end).max()), 1e-300)
            if it and float(np.abs(res).max()) <= tol * scale:
                return u, end, f, r
            J = self.S + C
            M = np.column_stack([-self.g, J[:, 1:]])                                     # unknowns: end, u[1:]
            dx = np.linalg.solve(M, -res - J[:, 0] * (target - u[0]))
            u = np.concatenate([[target], u[1:] + dx[1:]])
            end += float(dx[0])
        return None

    def solve(self, strength: float, toughness: float, penalty: float | None = None, steps: int = 60,
              drop: float = 0.1, tol: float = 1e-10) -> OpenHoleResult:
        """The path of a crack with the cohesive ``strength`` N [Pa] and ``toughness`` G [J/m²]. ``penalty`` [Pa/m]:
        initial stiffness of the law, default 200 N²/G, so that softening starts at 1/400 of the critical opening 2G/N;
        ``steps`` per critical opening. The path ends when the stress is ``drop`` below its peak. The cells at the hole
        edge have to be smaller than a quarter of the length E G/N² that governs the cohesive zone."""
        zone_length, first = self.modulus * toughness / strength ** 2, float(self.x[1] - self.x[0])
        if first > 0.25 * zone_length:
            raise ValueError(f"OpenHole: cells of {first:.3g} m at the hole edge do not resolve a cohesive zone of the "
                             f"length E G/N^2 = {zone_length:.3g} m; give a smaller `first`")
        k = 200.0 * strength ** 2 / toughness if penalty is None else float(penalty)
        law = CohesiveLaw(k, strength, strength, toughness, toughness, 1.0)
        u, end = np.zeros(len(self.x)), 0.0
        state = law.initial_state(self._w.size)
        onset, largest = 0.5 * strength / k, toughness / strength / steps                   # of one crack face
        W = 0.5 * self.width
        opening, stress, displacement = [0.0], [0.0], [0.0]
        peak, zone, cells, complete, inc = 0.0, 0.0, 0, False, 0.5 * onset
        for _ in range(400 * steps):
            got = self._equilibrium(law, u, end, float(u[0]) + inc, state, tol)
            if got is None:
                inc *= 0.5
                if inc < 1e-9 * largest:
                    raise ArithmeticError(f"OpenHole: no equilibrium beyond the edge opening {2.0 * float(u[0]):g} m")
                continue
            u, end, f, r = got
            state = r.trial_state
            now = float(f.sum()) / W
            opening.append(2.0 * float(u[0]))
            stress.append(now)
            displacement.append(2.0 * end)
            if now > peak:
                damage = r.diagnostics["damage"].reshape(self._w.shape)
                part = ((damage > 0.0) & (damage < 1.0)).any(axis=1)
                peak, zone, cells = now, float(np.diff(self.x)[part].sum()), int(part.sum())
            elif now < (1.0 - drop) * peak:
                complete = True
                break
            inc = min(largest, 1.5 * inc)
        return OpenHoleResult(peak, np.array(opening), np.array(stress), np.array(displacement), zone, cells, complete)
