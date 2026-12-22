"""Steady heat conduction on the regular grid with film convection and thermal radiation on fixed and
design-dependent surfaces::

    −∇·(k ∇T) = q                                          in the part,
    −k ∂T/∂n = h (T − T_inf) + ε σ (T⁴ − T_env⁴)             on every wetted face (weight w_f in [0, 1]),
    T = T_s                                                on the heat sinks.

Discretisation: bilinear square / trilinear cube (:func:`toporlogy.fem.heat.conduction_matrix`), one unknown per node.
A face set (:class:`FaceSet`) carries one :class:`Film` (h, T_inf, ε, T_env) and a weight rule that says how much of
the face is wetted for the physical densities x̄ of the elements it belongs to:

=============  ==============================================  =========================================
rule           weight                                          use
=============  ==============================================  =========================================
fixed          1                                               a surface that is always there
density        x̄_a                                             an outer face, or the two broad sides of a
                                                               plate (2-D): cooled where there is material
difference     (x̄_a − x̄_b)²   (x̄_b = 0 on an outer face)        solid / void interface; a uniform grey region
                                                               has no interface
product        x̄_a (1 − x̄_b) + x̄_b (1 − x̄_a)                    the same on a 0/1 design, but a uniform grey
                                                               region counts as half wetted
=============  ==============================================  =========================================

Both interface rules equal the exposed area of the voxel solid on a 0/1 design, i.e. the *staircase* perimeter, which
does not converge to the perimeter of an inclined smooth surface (a 45° line is overestimated by √2): the cooling of
inclined faces is overestimated by the same factor. Surface integrals use three Gauss points per direction, exact for
T⁴ N with a linear / bilinear T.

Radiation is grey and diffuse to one environment temperature with view factor 1: no exchange between the part's own
faces (concave shapes are cooled too well), no solar load (add it as heat input). Temperatures are absolute when a
film radiates; ``stefan_boltzmann`` must be in the units of the model (default SI, W/(m² K⁴)).

The residual is the gradient of a strictly convex functional for T ≥ 0 (conduction, h ≥ 0 and ε σ T⁵/5 are convex),
so the solution is unique; Newton with the exact symmetric tangent and backtracking on that functional finds it. The
start is the uniform temperature of the global heat balance (independent of previous solves, so the state is a
function of the design). The adjoint uses the tangent at the solution: with λ = J⁻¹ ∂g/∂T,

    dg/dk_e = −s λ_eᵀ KE t_e,        dg/dw_f = −λ_fᵀ r_f(T),      r_f the film term of the face with weight 1.

:class:`SteadyHeatPhysics` is the Study physics (YAML ``physics: {type: heat_conduction}``). Pre-registered checks:
``docs/foundations/prereg/TMD_T1_steady_heat.md``. Sources: the conduction and film terms are textbook heat transfer
derived here; design-dependent convection by interface detection follows the idea reported for Bruns (2007) and
Alexandersen (2011) (records only, texts not read), the squared-difference weight is this library's choice.
"""
from __future__ import annotations

import itertools
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp
import torch
from scipy import ndimage

from toporlogy.core.domain import Domain, require_grid
from toporlogy.fem.heat import conduction_matrix, element_nodes
from toporlogy.solvers.direct import DirectSolver
from toporlogy.solvers.ordering import nested_dissection_blocks

__all__ = ["STEFAN_BOLTZMANN", "WEIGHT_RULES", "Film", "FaceSet", "exposed_faces", "interface_faces", "plate_sides",
           "HeatBalance", "SteadyHeat", "SteadyHeatPhysics", "HeatConvergenceError"]

STEFAN_BOLTZMANN = 5.670374419e-8            # W/(m² K⁴), CODATA 2018 (exact in the revised SI, rounded here)
WEIGHT_RULES = ("fixed", "density", "difference", "product")
_EPS = float(np.finfo(float).eps)
_G3 = (np.array([0.5 - 0.5 * np.sqrt(0.6), 0.5, 0.5 + 0.5 * np.sqrt(0.6)]), np.array([5.0, 8.0, 5.0]) / 18.0)


class HeatConvergenceError(RuntimeError):
    """Newton did not reach the residual tolerance; ``history`` holds the residual norms."""

    code = "heat_not_converged"

    def __init__(self, message: str, history: Sequence[float]) -> None:
        super().__init__(message)
        self.history = list(history)


@dataclass(frozen=True)
class Film:
    """Heat loss per wetted area φ(T) = h (T − T_inf) + ε σ (T⁴ − T_env⁴)."""

    h: float = 0.0
    T_inf: float = 0.0
    emissivity: float = 0.0
    T_env: float = 0.0

    def __post_init__(self) -> None:
        for name in ("h", "T_inf", "emissivity", "T_env"):
            if not np.isfinite(float(getattr(self, name))):
                raise ValueError(f"film {name} must be finite, got {getattr(self, name)!r}")
        if self.h < 0:
            raise ValueError(f"film coefficient h >= 0 is required, got {self.h}")
        if not 0.0 <= self.emissivity <= 1.0:
            raise ValueError(f"emissivity must lie in [0, 1], got {self.emissivity}")
        if self.emissivity > 0 and self.T_env < 0:
            raise ValueError(f"T_env is an absolute temperature (>= 0), got {self.T_env}")
        if self.h == 0 and self.emissivity == 0:
            raise ValueError("a film needs h > 0 (convection) and / or emissivity > 0 (radiation)")


@dataclass(frozen=True)
class FaceSet:
    """Faces with one film: ``nodes`` (nf, n) node numbers whose corner k sits at ``corners[k]`` of the unit face,
    ``area`` of one face, owner rows ``a`` and ``b`` (index into the active elements, −1: no neighbour)."""

    name: str
    nodes: np.ndarray
    corners: np.ndarray
    area: float
    a: np.ndarray
    b: np.ndarray
    film: Film
    rule: str = "density"
    N: np.ndarray = field(init=False, repr=False)            # (nq, n) shape functions at the Gauss points
    wq: np.ndarray = field(init=False, repr=False)            # (nq,) weights, sum 1

    def __post_init__(self) -> None:
        if self.rule not in WEIGHT_RULES:
            raise ValueError(f"weight rule: {' | '.join(WEIGHT_RULES)}, got {self.rule!r}")
        if len(self.nodes) == 0:
            raise ValueError(f"surface {self.name!r} has no face")
        d = self.corners.shape[1]
        pts = np.array(list(itertools.product(_G3[0], repeat=d)))
        wts = np.array([np.prod(w) for w in itertools.product(_G3[1], repeat=d)])
        N = np.prod(np.where(self.corners[None] == 1, pts[:, None, :], 1.0 - pts[:, None, :]), axis=2)
        object.__setattr__(self, "N", N)
        object.__setattr__(self, "wq", wts)

    @property
    def n(self) -> int:
        return len(self.nodes)

    def weights(self, x: torch.Tensor) -> torch.Tensor:
        """Wetted fraction of every face for the densities ``x`` of the active elements (differentiable)."""
        if self.rule == "fixed":
            return torch.ones(self.n, dtype=x.dtype)
        xa = x[torch.as_tensor(self.a)]
        if self.rule == "density":
            return xa
        has = torch.as_tensor(self.b >= 0)
        xb = torch.where(has, x[torch.as_tensor(np.maximum(self.b, 0))], torch.zeros_like(xa))
        if self.rule == "difference":
            return (xa - xb) ** 2
        return xa * (1.0 - xb) + xb * (1.0 - xa)


# ------------------------------------------------------------------------------------------------ faces of the grid
def _axis_faces(domain: Domain, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Unit-cube corners (n, dim) of a face normal to axis k at coordinate 0, and their in-face coordinates."""
    c = np.indices((2,) * domain.dim).reshape(domain.dim, -1).T
    c = c[c[:, k] == 0]
    return c, np.delete(c, k, axis=1)


def _rows(domain: Domain) -> np.ndarray:
    """Row of every box element in the active-element arrays (−1: inactive), box shape."""
    r = np.full(domain.ne, -1, np.int64)
    r[domain.active_elements] = np.arange(domain.n_active)
    return r.reshape(domain.shape)


def _face_area(domain: Domain) -> float:
    return domain.h ** 2 if domain.dim == 3 else domain.h * domain.thickness


def exposed_faces(domain: Domain, film: Film, nodes: Any = None, rule: str = "density", name: str = "surface"
                  ) -> FaceSet:
    """Faces of active elements without an active neighbour (the outer surface of the voxel part); with ``nodes``
    only the faces whose corners all belong to that set. ValueError when no face is left."""
    require_grid(domain, "exposed_faces")
    rows = _rows(domain)
    keep = np.ones(domain.nn, bool)
    if nodes is not None:
        keep[:] = False
        keep[np.asarray(nodes, np.int64)] = True
    F, A = [], []
    corners = np.zeros((0, domain.dim - 1))
    for k in range(domain.dim):
        base, corners_k = _axis_faces(domain, k)
        corners = corners_k                                   # the same in-face pattern for every axis
        for s in (0, 1):
            shifted = np.full(domain.shape, -1, np.int64)
            src, dst = [slice(None)] * domain.dim, [slice(None)] * domain.dim
            src[k], dst[k] = (slice(1, None), slice(None, -1)) if s else (slice(None, -1), slice(1, None))
            shifted[tuple(dst)] = rows[tuple(src)]
            idx = np.argwhere((rows >= 0) & (shifted < 0))
            if not len(idx):
                continue
            off = base.copy()
            off[:, k] = s
            fn = np.stack([domain.node_number(idx + c) for c in off], axis=1)
            sel = keep[fn].all(axis=1)
            F.append(fn[sel])
            A.append(rows[tuple(idx[sel].T)])
    Fn, An = (np.concatenate(F), np.concatenate(A)) if F else (np.zeros((0, 2 ** (domain.dim - 1)), np.int64),
                                                               np.zeros(0, np.int64))
    if not len(Fn):
        raise ValueError(f"{name}: the selection contains no complete exposed face of the part")
    return FaceSet(name, Fn, corners, _face_area(domain), An, np.full(len(An), -1, np.int64), film, rule)


def interface_faces(domain: Domain, film: Film, rule: str = "difference", outer: bool = False,
                    name: str = "interface") -> FaceSet:
    """Faces between two active elements (the possible solid / void interfaces); ``outer`` adds the exposed faces of
    the part, wetted with void on their outer side."""
    require_grid(domain, "interface_faces")
    if rule not in ("difference", "product"):
        raise ValueError(f"interface rule: difference | product, got {rule!r}")
    rows = _rows(domain)
    F, A, B = [], [], []
    corners = np.zeros((0, domain.dim - 1))
    for k in range(domain.dim):
        if domain.shape[k] < 2:
            continue
        base, corners = _axis_faces(domain, k)
        lo, hi = [slice(None)] * domain.dim, [slice(None)] * domain.dim
        lo[k], hi[k] = slice(None, -1), slice(1, None)
        ra, rb = rows[tuple(lo)], rows[tuple(hi)]
        idx = np.argwhere((ra >= 0) & (rb >= 0))
        off = base.copy()
        off[:, k] = 1
        F.append(np.stack([domain.node_number(idx + c) for c in off], axis=1))
        A.append(ra[tuple(idx.T)])
        B.append(rb[tuple(idx.T)])
    if outer:
        e = exposed_faces(domain, film)
        F.append(e.nodes)
        A.append(e.a)
        B.append(e.b)
        corners = e.corners
    if not F or not sum(len(f) for f in F):
        raise ValueError("the part has no interface face")
    return FaceSet(name, np.concatenate(F), corners, _face_area(domain), np.concatenate(A), np.concatenate(B), film,
                   rule)


def plate_sides(domain: Domain, film: Film, name: str = "sides", faces: int = 2) -> FaceSet:
    """The broad sides of a 2-D part (a plate or fin of the domain's thickness): every active element loses heat
    through ``faces`` (1 or 2) squares of side h, weighted by its density."""
    require_grid(domain, "plate_sides")
    if domain.dim != 2:
        raise ValueError("plate_sides needs a 2-D domain (a 3-D part has its surfaces as faces)")
    if faces not in (1, 2):
        raise ValueError(f"faces: 1 or 2, got {faces}")
    el = domain.active_elements
    return FaceSet(name, element_nodes(domain, el), np.asarray(domain.corners, int), faces * domain.h ** 2,
                   np.arange(len(el)), np.full(len(el), -1, np.int64), film, "density")


# ------------------------------------------------------------------------------------------------ the solver
@dataclass(frozen=True)
class HeatBalance:
    """Heat flows of one load case (power): ``supplied`` by the heat input, leaving by ``convection``, ``radiation``
    and into the ``sinks``; ``residual`` = supplied − convection − radiation − sinks. ``per_surface`` maps each face
    set to its loss."""

    supplied: float
    convection: float
    radiation: float
    sinks: float
    residual: float
    scale: float
    per_surface: dict[str, float]


class SteadyHeat:
    """Nonlinear steady conduction (module notes).

    Parameters
    ----------
    domain : Domain
    sinks : sequence of (node numbers, temperature)
        Prescribed temperatures; a node given twice with different values is refused.
    faces : sequence of FaceSet
        Convecting / radiating surfaces.
    stefan_boltzmann : float
        σ in the units of the model.
    rtol, max_iter : float, int
        Newton stops when ‖R_free‖_∞ ≤ rtol · (largest nodal heat term) + rounding noise.
    """

    def __init__(self, domain: Domain, sinks: Sequence[tuple[Any, Any]] = (), faces: Sequence[FaceSet] = (),
                 stefan_boltzmann: float = STEFAN_BOLTZMANN, solver: Any = None, rtol: float = 1e-11,
                 max_iter: int = 60) -> None:
        require_grid(domain, "SteadyHeat")
        if not stefan_boltzmann > 0:
            raise ValueError("stefan_boltzmann > 0 is required")
        self.domain, self.faces, self.sigma = domain, list(faces), float(stefan_boltzmann)
        self.rtol, self.max_iter = float(rtol), int(max_iter)
        self.KE = conduction_matrix(domain.dim)
        self.geom = domain.h if domain.dim == 3 else domain.thickness
        self.elements = domain.active_elements
        self.enodes = element_nodes(domain, self.elements)
        active = np.unique(self.enodes)
        self.T_sink = np.full(domain.nn, np.nan)
        for nodes, value in sinks:
            n = np.unique(np.asarray(nodes, np.int64))
            if n.size and (n.min() < 0 or n.max() >= domain.nn):
                raise ValueError("sink node out of range")
            v = np.broadcast_to(np.asarray(value, float), n.shape)
            if not np.isfinite(v).all():
                raise ValueError("sink temperatures must be finite")
            old = self.T_sink[n]
            if np.any(~np.isnan(old) & (old != v)):
                raise ValueError("a sink node is given two different temperatures")
            self.T_sink[n] = v
        self.fixed = np.intersect1d(np.flatnonzero(~np.isnan(self.T_sink)), active)
        self.free = np.setdiff1d(active, self.fixed)
        if self.free.size == 0:
            raise ValueError("no free node")
        self.radiating = any(f.film.emissivity > 0 for f in self.faces)
        if self.radiating and self.fixed.size and self.T_sink[self.fixed].min() < 0:
            raise ValueError("radiation needs absolute temperatures: a sink temperature is negative")
        self._check_held()
        self.offsets = np.cumsum([0] + [f.n for f in self.faces])
        self.n_weights = int(self.offsets[-1])
        self._build_pattern()
        self.solver = solver if solver is not None else DirectSolver()
        self._order: np.ndarray | None = None
        self._blocks: np.ndarray | None = None
        self._factored: tuple[bytes, ...] | None = None
        self.n_solves = 0
        self.n_factor = 0
        self.last_iterations: list[int] = []
        self.last_history: list[list[float]] = []

    def _check_held(self) -> None:
        d = self.domain
        lab, n = ndimage.label(d.active, structure=np.ones((3,) * d.dim, bool))
        comp = lab.ravel()[self.elements]
        held = np.zeros(n + 1, bool)
        on = np.zeros(d.nn, bool)
        on[self.fixed] = True
        for f in self.faces:
            on[f.nodes.ravel()] = True
        np.logical_or.at(held, comp, on[self.enodes].any(axis=1))
        if not held[1:].all():
            raise ValueError(f"{int((~held[1:]).sum())} of {n} separate parts of the active region have neither a heat "
                             "sink nor a cooled surface: their steady temperature is undefined")

    def _build_pattern(self) -> None:
        nf = len(self.free)
        gmap = np.full(self.domain.nn, -1, np.int64)
        gmap[self.free] = np.arange(nf)
        self._sel, keys = [], []
        for nodes in [self.enodes] + [f.nodes for f in self.faces]:
            m = nodes.shape[1]
            r = gmap[np.repeat(nodes, m, axis=1).ravel()]
            c = gmap[np.tile(nodes, (1, m)).ravel()]
            keep = np.flatnonzero((r >= 0) & (c >= 0) & (r <= c))
            self._sel.append(keep)
            keys.append(r[keep] * nf + c[keep])
        ukey, inv = np.unique(np.concatenate(keys), return_inverse=True)
        self._inv = np.split(inv.astype(np.int64).ravel(), np.cumsum([len(k) for k in keys])[:-1])
        self._P = sp.csr_matrix((np.zeros(len(ukey)), (ukey // nf, ukey % nf)), shape=(nf, nf))

    # ------------------------------------------------------------------ terms
    def weights(self, x_active: torch.Tensor) -> torch.Tensor:
        """Concatenated wetted fractions of every face set for the densities of the active elements."""
        if not self.faces:
            return torch.zeros(0, dtype=x_active.dtype)
        return torch.cat([f.weights(x_active) for f in self.faces])

    def _split(self, w: np.ndarray) -> list[np.ndarray]:
        return [w[a:b] for a, b in zip(self.offsets[:-1], self.offsets[1:], strict=True)]

    def _film(self, f: FaceSet, T: np.ndarray, order: int) -> np.ndarray:
        """φ (order 0), φ' (1) or the potential ∫φ dT (−1) at the Gauss points, (nf, nq)."""
        Tq = T[f.nodes] @ f.N.T
        m, s = f.film, self.sigma * f.film.emissivity
        if order == 0:
            return m.h * (Tq - m.T_inf) + (s * (Tq ** 4 - m.T_env ** 4) if s else 0.0)
        if order == 1:
            return m.h + (4.0 * s * Tq ** 3 if s else np.zeros_like(Tq))
        return m.h * (0.5 * Tq ** 2 - m.T_inf * Tq) + (s * (0.2 * Tq ** 5 - m.T_env ** 4 * Tq) if s else 0.0)

    def face_residual(self, f: FaceSet, T: np.ndarray) -> np.ndarray:
        """(nf, n) nodal heat loss of every face with weight 1."""
        return f.area * np.einsum("fq,q,qa->fa", self._film(f, T, 0), f.wq, f.N)

    def _residual(self, k: np.ndarray, w: list[np.ndarray], T: np.ndarray, Q: np.ndarray
                  ) -> tuple[np.ndarray, np.ndarray]:
        """Residual R = K(k) T + films − Q on all nodes, and the sum of the absolute terms (stopping and rounding
        scale). The conduction term uses temperature differences inside each element (KE 1 = 0), so its size does not
        grow with the absolute temperature level."""
        nn = self.domain.nn
        Te = T[self.enodes]
        Te = Te - Te.min(axis=1, keepdims=True)                       # KE 1 = 0: only differences conduct
        c = self.geom * k[:, None]
        R = np.bincount(self.enodes.ravel(), weights=(c * (Te @ self.KE)).ravel(), minlength=nn)
        mag = np.bincount(self.enodes.ravel(), weights=(c * (np.abs(Te) @ np.abs(self.KE))).ravel(), minlength=nn)
        for f, wf in zip(self.faces, w, strict=True):
            r = wf[:, None] * self.face_residual(f, T)
            R += np.bincount(f.nodes.ravel(), weights=r.ravel(), minlength=nn)
            mag += np.bincount(f.nodes.ravel(), weights=np.abs(r).ravel(), minlength=nn)
        return R - Q, mag + np.abs(Q)

    def _rounding(self, k: np.ndarray, T: np.ndarray) -> float:
        """Residual that the rounding of T itself can leave: 8 ε max_i Σ_j |K_ij| |T_j|. It matters only when a part of
        the design with heat has lost its connection to every sink (temperatures of 1e6 K through the void)."""
        c = self.geom * k[:, None]
        m = np.bincount(self.enodes.ravel(), weights=(c * (np.abs(T[self.enodes]) @ np.abs(self.KE))).ravel())
        return 8.0 * _EPS * float(m.max())

    def _tangent(self, k: np.ndarray, w: list[np.ndarray], T: np.ndarray) -> sp.csr_matrix:
        """Upper triangle of the reduced tangent."""
        data = np.bincount(self._inv[0], weights=(self.geom * k[:, None] * self.KE.ravel()[None, :]).ravel()[
            self._sel[0]], minlength=self._P.nnz)
        for i, (f, wf) in enumerate(zip(self.faces, w, strict=True), start=1):
            M = f.area * np.einsum("f,fq,q,qa,qb->fab", wf, self._film(f, T, 1), f.wq, f.N, f.N, optimize=True)
            data += np.bincount(self._inv[i], weights=M.ravel()[self._sel[i]], minlength=self._P.nnz)
        A = self._P.copy()
        A.data = data
        return A

    def _potential(self, k: np.ndarray, w: list[np.ndarray], T: np.ndarray, Q: np.ndarray) -> float:
        Te = T[self.enodes]
        p = 0.5 * self.geom * float(np.einsum("e,ea,ab,eb->", k, Te, self.KE, Te, optimize=True)) - float(Q @ T)
        for f, wf in zip(self.faces, w, strict=True):
            p += f.area * float(np.einsum("f,fq,q->", wf, self._film(f, T, -1), f.wq))
        return p

    def _factor(self, k: np.ndarray, w: np.ndarray, T: np.ndarray) -> None:
        """Factorise the tangent; a linear model (no radiation) keeps it while k and w stay the same."""
        key = (k.tobytes(), w.tobytes()) if not self.radiating else (k.tobytes(), w.tobytes(), T.tobytes())
        if self._factored == key:
            return
        A = self._tangent(k, self._split(w), T)
        if isinstance(self.solver, DirectSolver):
            if self._order is None:
                self._order, self._blocks = nested_dissection_blocks(tuple(n + 1 for n in self.domain.shape), 1,
                                                                     self.free)
            self.solver.factor(A, order=self._order, blocks=self._blocks)
        else:
            self.solver.factor(A)
        self._factored = key
        self.n_factor += 1

    def _solve_factored(self, b: np.ndarray) -> np.ndarray:
        x = np.asarray(self.solver.solve(b)).reshape(b.shape)
        if not np.isfinite(x).all():
            raise HeatConvergenceError("the linear solve returned NaN or Inf (singular tangent: a part that is held "
                                       "only by a design-dependent surface whose weight vanished?)", [])
        return x

    # ------------------------------------------------------------------ state
    def _start(self, w: list[np.ndarray], Q: np.ndarray) -> np.ndarray:
        """Uniform temperature: the largest prescribed or ambient temperature, and with radiation at least the one of
        the global balance Σ Q = Σ w A [h (T − T_inf) + ε σ (T⁴ − T_env⁴)] of the radiating faces."""
        refs = [float(self.T_sink[self.fixed].max())] if self.fixed.size else []
        q, ce, cc = max(float(Q.sum()), 0.0), 0.0, 0.0
        for f, wf in zip(self.faces, w, strict=True):
            m, a = f.film, f.area * float(wf.sum())
            if m.h > 0:
                refs.append(m.T_inf)
            if m.emissivity > 0:
                refs.append(m.T_env)
                ce += self.sigma * m.emissivity * a
                cc += self.sigma * m.emissivity * a * m.T_env ** 4
        T0 = max(refs)
        if ce > 0:
            T0 = max(T0, ((q + cc) / ce) ** 0.25)
        T = np.full(self.domain.nn, T0)
        T[self.fixed] = self.T_sink[self.fixed]
        return T

    def _newton(self, k: np.ndarray, w: np.ndarray, Q: np.ndarray) -> np.ndarray:
        ws, fr = self._split(w), self.free
        T = self._start(ws, Q)
        hist: list[float] = []
        R, mag = self._residual(k, ws, T, Q)
        for it in range(self.max_iter + 1):
            nr, big = float(np.abs(R[fr]).max()), float(mag[fr].max())
            hist.append(nr)
            if nr <= self.rtol * big or big == 0.0 or nr <= self._rounding(k, T):
                self.last_iterations.append(it)
                self.last_history.append(hist)
                return T
            if it == self.max_iter:
                break
            self._factor(k, w, T)
            dT = np.zeros_like(T)
            dT[fr] = -self._solve_factored(R[fr])
            step, p0 = 1.0, self._potential(k, ws, T, Q)
            for _ in range(40):
                Tn = T + step * dT
                if not self.radiating or Tn[fr].min() >= 0.0:
                    Rn, magn = self._residual(k, ws, Tn, Q)
                    pn = self._potential(k, ws, Tn, Q)
                    if pn <= p0 + 1e3 * _EPS * abs(p0) or float(np.abs(Rn[fr]).max()) < nr:
                        break
                step *= 0.5
            else:
                break
            T, R, mag = Tn, Rn, magn
        self.last_history.append(hist)
        raise HeatConvergenceError(f"steady heat: Newton stopped at ‖R‖_∞ = {hist[-1]:.3e} after {len(hist) - 1} "
                                   f"iterations (tolerance {self.rtol:g} × the largest nodal heat term)", hist)

    def _arrays(self, k: Any, w: Any, Q: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        ka, wa, Qa = np.asarray(k, float), np.asarray(w, float).reshape(-1), np.asarray(Q, float)
        Qa = Qa[:, None] if Qa.ndim == 1 else Qa
        if ka.shape != (len(self.elements),):
            raise ValueError(f"conductivities must have {len(self.elements)} entries, got {ka.shape}")
        if wa.shape != (self.n_weights,):
            raise ValueError(f"weights must have {self.n_weights} entries (faces), got {wa.shape}")
        if Qa.shape[0] != self.domain.nn:
            raise ValueError(f"Q has {Qa.shape[0]} rows, the domain {self.domain.nn} nodes")
        if not (np.isfinite(ka).all() and (ka > 0).all()):
            raise ValueError("conductivities must be finite and > 0")
        if not (np.isfinite(wa).all() and np.isfinite(Qa).all()):
            raise ValueError("weights and heat input must be finite")
        if wa.size and wa.min() < 0:
            raise ValueError("face weights must be >= 0")
        return ka, wa, Qa

    def solve_numpy(self, k: Any, w: Any, Q: Any) -> np.ndarray:
        """Temperatures (nn, n_cases) for element conductivities ``k``, face weights ``w`` and nodal heat ``Q``. Nodes
        of no active element are 0."""
        ka, wa, Qa = self._arrays(k, w, Q)
        self.last_iterations, self.last_history = [], []
        T = np.column_stack([self._newton(ka, wa, Qa[:, c]) for c in range(Qa.shape[1])])
        on = np.zeros(self.domain.nn, bool)
        on[self.enodes.ravel()] = True
        T[~on] = 0.0
        self.n_solves += 1
        return T

    def solve(self, k: torch.Tensor, w: torch.Tensor, Q: Any) -> torch.Tensor:
        """Differentiable temperatures (nn, n_cases) in ``k`` and ``w``."""
        out: torch.Tensor = _SteadySolve.apply(k, w, self, np.asarray(Q, float))
        return out

    def balance(self, k: Any, w: Any, T: Any, Q: Any) -> HeatBalance:
        """Heat flows of one load case at the temperatures ``T`` (nn,)."""
        ka, wa, Qa = self._arrays(k, w, Q)
        Tv, q = np.asarray(T, float).reshape(-1), Qa[:, 0]
        ws = self._split(wa)
        R, mag = self._residual(ka, ws, Tv, q)
        conv = rad = 0.0
        per: dict[str, float] = {}
        for f, wf in zip(self.faces, ws, strict=True):
            Tq = Tv[f.nodes] @ f.N.T
            m, s = f.film, self.sigma * f.film.emissivity
            c = f.area * float(np.einsum("f,fq,q->", wf, m.h * (Tq - m.T_inf), f.wq))
            r = f.area * float(np.einsum("f,fq,q->", wf, s * (Tq ** 4 - m.T_env ** 4), f.wq)) if s else 0.0
            conv, rad = conv + c, rad + r
            per[f.name] = per.get(f.name, 0.0) + c + r
        into_sinks = -float(R[self.fixed].sum())              # R at a sink node is the heat the sink supplies
        supplied = float(q[np.unique(self.enodes)].sum())
        return HeatBalance(supplied, conv, rad, into_sinks, supplied - conv - rad - into_sinks,
                           max(abs(supplied), abs(conv), abs(rad), abs(into_sinks), float(mag.max())), per)


class _SteadySolve(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, k: torch.Tensor, w: torch.Tensor, model: SteadyHeat, Q: np.ndarray) -> torch.Tensor:
        kn, wn = k.detach().cpu().double().numpy(), w.detach().cpu().double().numpy()
        T = model.solve_numpy(kn, wn, Q)
        ctx.model, ctx.k, ctx.w, ctx.T, ctx.dtype = model, kn.copy(), wn.copy(), T, k.dtype
        return torch.from_numpy(T.copy()).to(dtype=torch.float64)

    @staticmethod
    def backward(ctx: Any, gT: torch.Tensor) -> tuple[Any, Any, None, None]:
        m: SteadyHeat = ctx.model
        G = gT.detach().cpu().double().numpy()
        dk, dw = np.zeros(len(m.elements)), np.zeros(m.n_weights)
        for c in range(G.shape[1]):
            if not np.any(G[m.free, c]):
                continue
            T = ctx.T[:, c]
            m._factor(ctx.k, ctx.w, T)
            lam = np.zeros_like(T)
            lam[m.free] = m._solve_factored(G[m.free, c])
            dk -= m.geom * np.einsum("ea,ab,eb->e", lam[m.enodes], m.KE, T[m.enodes])
            for f, a, b in zip(m.faces, m.offsets[:-1], m.offsets[1:], strict=True):
                dw[a:b] -= np.einsum("fa,fa->f", lam[f.nodes], m.face_residual(f, T))
        return torch.from_numpy(dk).to(ctx.dtype), torch.from_numpy(dw).to(ctx.dtype), None, None


class SteadyHeatPhysics:
    """Study physics ``heat_conduction``: the state is the nodal temperature, the loads are nodal heat flows.

    Conductivity k_e = ``conductivity`` · E_e / ``E0`` with E from the study's interpolation (E contains the solid
    fraction). The study passes the physical density as well (``needs_density``), because the wetted faces depend on it.
    ``Q``: (nn,) or (nn, n_cases) design-independent heat input.
    """

    name = "heat_conduction"
    needs_density = True

    def __init__(self, model: SteadyHeat, Q: Any, conductivity: float = 1.0, E0: float = 1.0) -> None:
        for key, v in (("conductivity", conductivity), ("E0", E0)):
            if not (np.isfinite(float(v)) and float(v) > 0):
                raise ValueError(f"{key} > 0 is required, got {v}")
        q = np.asarray(Q, float)
        q = q[:, None] if q.ndim == 1 else q
        if q.shape[0] != model.domain.nn:
            raise ValueError(f"Q must have {model.domain.nn} rows (nodes), got {q.shape}")
        self.model, self.domain, self.state_loads = model, model.domain, q
        self.state_dofs = model.domain.nn
        self.conductivity, self.E0 = float(conductivity), float(E0)
        self.elements = model.elements
        self.n_solves = 0

    @property
    def free(self) -> np.ndarray:
        """Unknowns of the state that no support fixes."""
        return self.model.free

    @property
    def reference_temperature(self) -> float:
        """The coldest sink, ambient or environment temperature: the level heat flows to."""
        m = self.model
        refs = [float(m.T_sink[m.fixed].min())] if m.fixed.size else []
        for f in m.faces:
            refs += ([f.film.T_inf] if f.film.h > 0 else []) + ([f.film.T_env] if f.film.emissivity > 0 else [])
        return min(refs)

    def point_fields(self, U: np.ndarray) -> dict[str, np.ndarray]:
        """Nodal fields of a state for output files: ``temperature_<case>``."""
        return {f"temperature_{c}": t for c, t in enumerate(np.asarray(U, float).reshape(self.domain.nn, -1).T)}

    def describe(self) -> list[str]:
        """One line per heat load case, sink set and cooled surface (``toporlogy validate``)."""
        m = self.model
        out = [f"heat input {float(q.sum()):.6g} (power) on {int(np.count_nonzero(q))} nodes"
               for q in self.state_loads.T]
        if m.fixed.size:
            t = m.T_sink[m.fixed]
            level = f"{t.min():g}" if t.min() == t.max() else f"{t.min():g} ... {t.max():g}"
            out.append(f"heat sinks: {m.fixed.size} nodes at temperature {level}")
        for f in m.faces:
            parts = [f"convection h = {f.film.h:g} to {f.film.T_inf:g}"] if f.film.h > 0 else []
            if f.film.emissivity > 0:
                parts.append(f"radiation eps = {f.film.emissivity:g} to {f.film.T_env:g}")
            out.append(f"{f.name}: {f.n} faces, weight {f.rule}, {', '.join(parts)}")
        return out

    def conductivities(self, E_active: torch.Tensor) -> torch.Tensor:
        return E_active * (self.conductivity / self.E0)

    def solve(self, E_active: torch.Tensor, F: Any, x_active: torch.Tensor | None = None) -> torch.Tensor:
        """Temperatures (nn, n_cases), differentiable in the moduli and the densities."""
        if x_active is None:
            if any(f.rule != "fixed" for f in self.model.faces):
                raise ValueError("heat_conduction has density-weighted surfaces: solve needs x_active")
            x_active = torch.ones_like(E_active)
        self.n_solves += 1
        return self.model.solve(self.conductivities(E_active), self.model.weights(x_active), F)

    def balances(self, E_active: Any, x_active: Any, T: Any) -> list[HeatBalance]:
        """:class:`HeatBalance` of every load case at the temperatures ``T`` (nn, n_cases)."""
        k = np.asarray(E_active, float) * (self.conductivity / self.E0)
        w = self.model.weights(torch.as_tensor(np.asarray(x_active, float))).numpy()
        Tm = np.asarray(T, float).reshape(self.domain.nn, -1)
        return [self.model.balance(k, w, Tm[:, c], self.state_loads[:, c]) for c in range(Tm.shape[1])]
