"""Sound in a fluid at rest on a general mesh: natural frequencies of a cavity, the field of vibrating walls and point
sources at one frequency, walls that absorb, and sound that leaves into the open.

**Equations.** Small changes of pressure p e^{iωt} about rest, with the density ρ and the speed of sound c:

    ∇·(∇p/ρ) + ω² p/(ρ c²) = −iω q ,        iωρ v = −∇p ,

q: volume that a source gives per volume and time. The weak form has the matrices of heat conduction with κ = 1/ρ and
of a heat capacity 1/(ρ c²); a wall that moves into the fluid with the normal velocity v_n is a source:

    (K − ω² M + iω Σ B_Z/Z) p = iω (∮ v_n N dS + Σ Q N) .

A wall without a word is rigid. Loss in the fluid: ρ c² becomes ρ c² (1 + iη). All amplitudes are peak values and
complex; e^{iωt} is the convention of the whole library, so a wave that leaves has e^{−ikr}.

**Walls that absorb** (:meth:`SoundModel.lining`): Z = p/v_n, v_n into the wall, a number or a function of ω. A plane
wave comes back from it with R = (Z − ρc)/(Z + ρc) and loses 1 − |R|². Re Z < 0 would be a wall that feeds the sound; it
is refused.

**Into the open.** Two ways, and the first needs a round border far away:

* :meth:`SoundModel.leaves`: on the border acts the impedance of a wave that spreads from ``centre``,
  1/Z = 1/(ρc) + 1/(iωρ r) in space and 1/(ρc) + 1/(2iωρ r) in the plane, or that of a plane wave. Exact for one wave
  only (a sphere that breathes, a plane wave).
* :meth:`SoundModel.absorb_outside`: a layer of cells around a box or a ball in which the coordinate across it is
  stretched, dx̃/dx = 1 − iσ/ω, so that waves die out and nothing comes back, at any angle. σ = c/(L − x), with x the
  depth in the layer of the thickness L, has an infinite integral: a wave that enters at a right angle becomes
  e^{−ikx}(1 − x/L), zero at the end, for every frequency and without a number to choose. What is left is the error of
  the cells.

**Power.** Multiplying the equations by p* and taking the imaginary part gives a ledger without a rest: what the walls
and sources put in is what the linings, the fluid and the open take, to rounding (:meth:`SoundField.power`).

**Far away** (:meth:`SoundField.beyond`): p outside the mesh from p and ∂p/∂n on the body,

    p(x) = ∮ (G ∂p/∂n − p ∂G/∂n) dS ,   G = e^{−ikR}/(4πR) ,  −(i/4) H₀⁽²⁾(kR) in the plane,

n out of the fluid. ∂p/∂n is known there (the walls say it), so no derivative of the solution is needed.

**How fine.** Cells of the size h and the degree d let a wave run with a wrong length: the relative error of k is
½ (d!/(2d)!)² (kh)^{2d}/(2d + 1), (kh)²/24 for linear cells and (kh)⁴/1440 for quadratic ones, and it adds up along the
way. :meth:`SoundModel.lag` says how many degrees that makes across the mesh; more than ten give a warning.

**Not here:** flow, sound that is loud enough to steepen, losses in thin layers at walls, porous materials (only their
Z), noise that is not given. Checks: ``docs/foundations/prereg/FD_A01_sound.md``.
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.special import hankel2

from toporlogy.core.validity import ValidityWarning
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.locate import interpolate, locate
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ModelError, OnMesh, Where
from toporlogy.fem.mesh.problem import HeatProblem
from toporlogy.references import cite
from toporlogy.solvers.eigen_count import CertifiedModes, certified_modes
from toporlogy.solvers.linear_system import LinearReport, LinearSolver

__all__ = ["CavityModes", "SoundField", "SoundMedium", "SoundModel", "dry_air", "sound_level", "total_level"]

HEARING = 20e-6
"""Reference of a sound pressure level in air, pascal (root mean square)."""


@dataclass(frozen=True)
class SoundMedium:
    """A fluid: density ``rho``, speed of sound ``c``, loss factor ``loss`` η of ρ c² (1 + iη)."""

    rho: float
    c: float
    loss: float = 0.0

    def __post_init__(self) -> None:
        if not (self.rho > 0.0 and self.c > 0.0 and 0.0 <= self.loss < 1.0):
            raise ValueError("a fluid needs rho > 0, c > 0 and 0 <= loss < 1")


def dry_air(kelvin: float = 293.15, pressure: float = 101325.0) -> SoundMedium:
    """Dry air as an ideal gas with R = 287.05 J/(kg K) and γ = 1.4, in SI units."""
    if not (kelvin > 0.0 and pressure > 0.0):
        raise ValueError("a temperature in kelvin and a pressure > 0 are required")
    return SoundMedium(pressure / (287.05 * kelvin), math.sqrt(1.4 * 287.05 * kelvin))


def sound_level(p: Any, reference: float = HEARING) -> np.ndarray:
    """Sound pressure level in decibels of the amplitudes ``p``: 20 log₁₀(|p|/(√2 p₀))."""
    with np.errstate(divide="ignore"):
        return np.asarray(20.0 * np.log10(np.abs(np.asarray(p)) / (math.sqrt(2.0) * reference)))


def total_level(levels: Any, axis: int = -1) -> np.ndarray:
    """The level of several tones or sources together that do not know of each other: their powers add, not their
    levels."""
    v = np.asarray(levels, float)
    with np.errstate(divide="ignore"):
        return np.asarray(10.0 * np.log10(np.sum(10.0 ** (v / 10.0), axis=axis)))


@dataclass(frozen=True, eq=False)
class _Layer:
    """Cells in which the coordinates are stretched: around a box ``lo``, ``hi`` or, with ``centre``, a ball of the
    radius ``lo[0]``. ``ends``: thickness per axis and side, or of the shell."""

    cells: np.ndarray
    lo: np.ndarray
    hi: np.ndarray
    ends: np.ndarray                                                         # (dim, 2) of a box, (1, 1) of a ball
    centre: np.ndarray | None = None

    def stretched(self, x: np.ndarray, c: np.ndarray, omega: float, around: bool) -> tuple[np.ndarray, np.ndarray]:
        """(..., d, d) factor of ∇p·∇q and (...,) factor of p q at the points ``x`` (..., d)."""
        d, a = x.shape[-1], c / omega
        if self.centre is not None:
            y = x - self.centre
            r = np.linalg.norm(y, axis=-1)
            t, L = np.maximum(r - self.lo[0], 0.0), float(self.ends[0, 0])
            s, q = 1.0 - 1j * a / (L - t), 1.0 + 1j * a * np.log(1.0 - t / L) / r
            n, m = y / r[..., None], 3 if d == 3 or around else 2
            nn = n[..., :, None] * n[..., None, :]
            across, along = q ** (m - 1) / s, s * q ** (m - 3)
            return across[..., None, None] * nn + along[..., None, None] * (np.eye(d) - nn), s * q ** (m - 1)
        s = np.ones(x.shape, complex)
        ring = np.ones(x.shape[:-1], complex)
        for i in range(d):
            for side, t in enumerate((self.lo[i] - x[..., i], x[..., i] - self.hi[i])):
                L = float(self.ends[i, side])
                if L > 0.0:
                    on = t > 0.0
                    s[..., i] = np.where(on, 1.0 - 1j * a / (L - np.where(on, t, 0.0)), s[..., i])
                    if around and i == 0 and side == 1:
                        ring = np.where(on, 1.0 + 1j * a * np.log(1.0 - np.where(on, t, 0.0) / L) / x[..., 0], ring)
        J = ring * s.prod(axis=-1)
        out = np.zeros((*x.shape, d), complex)
        for i in range(d):
            out[..., i, i] = J / s[..., i] ** 2
        return out, J


@dataclass(frozen=True, eq=False)
class _Lining:
    name: str
    facets: np.ndarray
    B: sp.csr_matrix                                                                                    # ∮ N Nᵀ dS
    Z: Callable[[float], complex]


@dataclass(frozen=True, eq=False)
class _Mover:
    name: str
    facets: np.ndarray
    velocity: Callable[[np.ndarray, np.ndarray], np.ndarray]                       # (points, normals) → into the fluid
    b: np.ndarray                                                                                      # ∮ v_n N dS


@cite("berenger_1994", "bermudez_2007", note="the layer that swallows waves and its profile")
@cite("ihlenburg_babuska_1997", note="how far waves get out of step on a mesh")
class SoundModel(OnMesh):
    """A fluid that fills ``mesh`` (module notes). ``fluid``: one :class:`SoundMedium`, or one per region by name.
    ``thickness``: of a plane part; ``around``: the mesh is half of the section of a body of revolution about x = 0."""

    def __init__(self, mesh: Mesh, fluid: SoundMedium | Mapping[str, SoundMedium], thickness: float = 1.0,
                 around: bool = False) -> None:
        self.mesh, self.around, self.thickness = mesh, bool(around), float(thickness)
        if isinstance(fluid, Mapping):
            of = np.full(mesh.n_cells, -1)
            media = list(fluid.values())
            for i, name in enumerate(fluid):
                of[mesh.region(name)] = i
            if (of < 0).any():
                raise ModelError(f"{int((of < 0).sum())} cell(s) belong to no region with a fluid")
        else:
            media, of = [fluid], np.zeros(mesh.n_cells, np.int64)
        self.rho, self.c, self.loss = (np.array([getattr(m, k) for m in media], float)[of] for k in
                                       ("rho", "c", "loss"))
        self.problem = HeatProblem(mesh, 1.0 / self.rho, self.thickness, around=around)
        self.layer: _Layer | None = None
        self.linings: list[_Lining] = []
        self.movers: list[_Mover] = []
        self.sources: list[tuple[str, np.ndarray, complex, np.ndarray]] = []                  # name, place, Q, N(place)
        self._given: list[tuple[np.ndarray, complex]] = []
        self._matrices: tuple[sp.csr_matrix, sp.csr_matrix] | None = None

    @property
    def n(self) -> int:
        return self.mesh.n_nodes

    # ------------------------------------------------------------------ walls and sources
    def _named(self, name: str | None, kind: str, where: Any) -> str:
        taken = [*(w.name for w in self.linings), *(w.name for w in self.movers), *(s[0] for s in self.sources)]
        name = name or (where if isinstance(where, str) else f"{kind} {len(taken) + 1}")
        if name in [*taken, "fluid", "layer", "given pressure", "rest"]:
            raise ModelError(f"the name {name!r} is taken: every wall and source needs its own")
        return name

    def moves(self, where: Where, velocity: Any, name: str | None = None) -> None:
        """A wall that vibrates: ``velocity`` into the fluid (a number), the velocity of the wall as a vector, or a
        function of the points (n, dim) with one of the two as its value; complex peak values."""
        f = self.facets(where)

        def into(x: np.ndarray, normal: np.ndarray) -> np.ndarray:
            n, dim = x[..., 0].size, x.shape[-1]
            v = np.asarray(velocity(x.reshape(-1, dim)) if callable(velocity) else velocity, complex)
            if v.shape == (n, dim) or v.shape == (dim,) and not callable(velocity):
                w = np.broadcast_to(v, (n, dim)).reshape(x.shape)
                return np.asarray(-np.einsum("...i,...i->...", w, normal))
            if v.shape not in ((), (n,)):
                raise ModelError(f"velocity: a number or a vector of {dim}, or a function that gives one of the two "
                                 f"for each point; got the shape {v.shape}")
            return np.broadcast_to(v, (n,)).reshape(x.shape[:-1])
        fg, f = self.problem.facet_geometry(f)
        v = into(fg.x, fg.normal)
        w = fg.dS * (self.thickness if self.mesh.dim == 2 else 1.0)
        fe, dofs = np.einsum("qa,fq,fq->fa", fg.N, v, w), self.problem.facet_dofs(f)
        b = assemble_vector(self.n, dofs, fe.real) + 1j * assemble_vector(self.n, dofs, fe.imag)
        self.movers.append(_Mover(self._named(name, "wall", where), f, into, b))

    def lining(self, where: Where, Z: complex | Callable[[float], complex], name: str | None = None) -> None:
        """A wall with the impedance ``Z`` = p/v_n (module notes), a number or a function of ω [rad/s]."""
        def same(omega: float) -> complex:
            return complex(Z)                                                                          # type: ignore
        self._line(self.facets(where), Z if callable(Z) else same, self._named(name, "lining", where))

    def _line(self, facets: np.ndarray, Z: Callable[[float], complex], name: str) -> None:
        fg, f = self.problem.facet_geometry(facets)
        B = Pattern(self.problem.facet_dofs(f), (self.n, self.n)).assemble(kn.facet_mass(fg, 1.0, self.thickness))
        self.linings.append(_Lining(name, f, B, Z))

    def leaves(self, where: Where, centre: Sequence[float] | None = None, name: str | None = None) -> None:
        """A border through which sound leaves (module notes): of waves that spread from ``centre``, else plane."""
        f = self.facets(where)
        rho, c = self._at_wall(f)
        if centre is None:
            self._line(f, lambda omega: rho * c, self._named(name, "open", where))
            return
        fg, _ = self.problem.facet_geometry(f)
        r = np.linalg.norm(fg.x - np.asarray(centre, float), axis=-1)
        if np.ptp(r) > 0.02 * r.mean():
            raise ModelError(f"leaves: the border is not round about {list(centre)}: its distance goes from "
                             f"{r.min():.4g} to {r.max():.4g}; use absorb_outside")
        R, turn = float(r.mean()), 1.0 if self.mesh.dim == 3 or self.around else 0.5
        self._line(f, lambda omega: 1.0 / (1.0 / (rho * c) + turn / (1j * omega * rho * R)),
                   self._named(name, "open", where))

    def plane_wave(self, where: Where, amplitude: complex, name: str = "wave") -> float:
        """A flat border at which a plane wave of this pressure ``amplitude`` comes in at a right angle, and through
        which what comes back leaves: v_n = (2 p₀ − p)/(ρc). The power that it brings, |p₀|² S/(2ρc)."""
        f = self.facets(where)
        rho, c = self._at_wall(f)
        fg, _ = self.problem.facet_geometry(f)
        if np.ptp(fg.normal.reshape(-1, self.mesh.dim), axis=0).max() > 1e-6:
            raise ModelError("plane_wave: the border is not flat")
        self._line(f, lambda omega: rho * c, self._named(f"back of {name}", "wave", where))
        self.moves(f, 2.0 * complex(amplitude) / (rho * c), name)
        w = float(fg.dS.sum()) * (self.thickness if self.mesh.dim == 2 else 1.0)
        return abs(amplitude) ** 2 * w / (2.0 * rho * c)

    def _at_wall(self, facets: np.ndarray) -> tuple[float, float]:
        v = np.unique(np.column_stack([self.rho[facets[:, 0]], self.c[facets[:, 0]]]), axis=0)
        if len(v) > 1:
            raise ModelError("the wall touches several fluids: one condition for each")
        return float(v[0, 0]), float(v[0, 1])

    def source(self, place: Sequence[float], strength: complex, name: str | None = None) -> None:
        """A point that gives the volume ``strength`` Q per time (peak value; per length in a plane part)."""
        x = np.asarray(place, float).reshape(1, -1)
        at = locate(self.mesh, x)
        if at.cell[0] < 0:
            raise ModelError(f"the source at {x[0].tolist()} lies outside the fluid")
        N = np.zeros(self.n)
        N[self.mesh.cells[at.cell[0]]] = self.mesh.ref.shape(at.xi)[0]
        self.sources.append((self._named(name, "source", None), x[0], complex(strength), N))

    def pressure(self, where: Where, value: complex = 0.0) -> None:
        """A given pressure amplitude; 0: the surface of a liquid, or an open end in the roughest model of one."""
        self._given.append((self.nodes(where), complex(value)))

    def absorb_outside(self, box: tuple[Sequence[float], Sequence[float]] | None = None,
                       ball: tuple[Sequence[float], float] | None = None) -> None:
        """Cells outside the ``box`` (lowest and highest corner) or the ``ball`` (centre, radius) swallow what comes in
        (module notes). Where the box ends at the border of the mesh, this border stays a wall."""
        if (box is None) == (ball is None):
            raise ValueError("absorb_outside: a box or a ball")
        if self.layer is not None:
            raise ModelError("there is a layer already")
        X, P = self.mesh.points, self.mesh.cell_points()
        used = X[self.mesh.used_nodes()]
        size = float(np.ptp(used, axis=0).max())
        tol = 1e-6 * size
        if ball is not None:
            centre, R = np.asarray(ball[0], float), float(ball[1])
            r = np.linalg.norm(P - centre, axis=-1)
            out = r.mean(axis=1) > R
            thick = float(np.linalg.norm(used - centre, axis=1).max()) - R
            cut = (r.min(axis=1) < R - 1e-3 * R) & (r.max(axis=1) > R + 1e-3 * R)
            layer = _Layer(np.flatnonzero(out), np.array([R]), np.array([R]), np.array([[thick]]), centre)
            end = np.linalg.norm(X - centre, axis=1) >= R + thick * (1.0 - 1e-6)
        else:
            assert box is not None
            lo, hi = (np.asarray(v, float) for v in box)
            ends = np.stack([lo - used.min(axis=0), used.max(axis=0) - hi], axis=1)
            ends[np.abs(ends) <= tol] = 0.0
            if (ends < 0.0).any() or not (hi > lo).all():
                raise ModelError("absorb_outside: the box has to lie inside the mesh")
            mid = P.mean(axis=1)
            out = ((mid < lo) | (mid > hi)).any(axis=1)
            cut = ((P.min(axis=1) < lo - tol) & (P.max(axis=1) > lo + tol) |
                   (P.min(axis=1) < hi - tol) & (P.max(axis=1) > hi + tol)).any(axis=1)
            layer = _Layer(np.flatnonzero(out), lo, hi, ends)
            end = ((lo - ends[:, 0] + tol >= X) & (ends[:, 0] > 0.0) |
                   (hi + ends[:, 1] - tol <= X) & (ends[:, 1] > 0.0)).any(axis=1)
        if not out.any() or out.all():
            raise ModelError("absorb_outside: some cells have to lie outside, and some inside")
        if cut.any():
            raise ModelError(f"absorb_outside: {int(cut.sum())} cell(s) lie on both sides of the border of the layer")
        self.layer = layer
        self._given.append((np.flatnonzero(end), 0.0))

    # ------------------------------------------------------------------ matrices
    @property
    def matrices(self) -> tuple[sp.csr_matrix, sp.csr_matrix]:
        """K and M of the module notes without the cells of the layer."""
        if self._matrices is None:
            on = np.ones(self.mesh.n_cells)
            if self.layer is not None:
                on[self.layer.cells] = 0.0
            g = self.problem.geom
            K = self.problem.pattern.assemble(kn.conduction(g, on / self.rho, self.thickness))
            self._matrices = K, self.problem.capacity(on / (self.rho * self.c ** 2))
        return self._matrices

    def _absorbing(self, omega: float) -> sp.csr_matrix | None:
        """The part K − ω² M of the layer."""
        if self.layer is None:
            return None
        cells, prob = self.layer.cells, self.problem
        g = prob.at(kn.rule(self.mesh.ref.cell, 2 * self.mesh.ref.highest + 2), cells)
        rho, c = self.rho[cells], self.c[cells]
        T, J = self.layer.stretched(g.x, np.broadcast_to(c[:, None], g.dV.shape), omega, self.around)
        w = g.dV * (self.thickness if self.mesh.dim == 2 else 1.0) / rho[:, None]
        Ke = np.einsum("eqai,eqij,eqbj,eq->eab", g.dNdx, T, g.dNdx, w, optimize=True) - \
            np.einsum("qa,qb,eq->eab", g.N, g.N, J * w * (omega / c[:, None]) ** 2, optimize=True)
        at = Pattern(prob.dofs_of(cells), (self.n, self.n))
        return sp.csr_matrix(at.assemble(Ke.real) + 1j * at.assemble(Ke.imag))

    def lag(self, frequency: float) -> float:
        """Degrees by which a wave of this frequency is out of step after it has crossed the mesh (module notes)."""
        d = self.mesh.ref.degree
        P = self.mesh.cell_points()[:, :self.mesh.ref.n_vertices]
        h = np.ptp(P, axis=1).max(axis=1)
        kh = 2.0 * np.pi * frequency * h / self.c
        wrong = 0.5 * (math.factorial(d) / math.factorial(2 * d)) ** 2 * kh ** (2 * d) / (2 * d + 1)
        across = float(np.linalg.norm(np.ptp(self.mesh.points[self.mesh.used_nodes()], axis=0)))
        k = 2.0 * np.pi * frequency / float(self.c.min())
        return float(np.degrees(np.median(wrong) * k * across))

    # ------------------------------------------------------------------ answers
    def modes(self, k: int = 10) -> CavityModes:
        """The ``k`` lowest natural frequencies with proof that none is missing. A cavity with rigid walls has the
        frequency zero, a constant pressure, once for each piece. Losses are left out; linings, open borders and layers
        are refused."""
        if self.layer is not None or self.linings:
            raise ModelError("natural frequencies are those of a cavity that keeps its sound: no linings, no open "
                             "borders and no layer")
        fixed = np.unique(np.concatenate([np.zeros(0, np.int64), *(n for n, _ in self._given)]))
        free = np.setdiff1d(self.mesh.used_nodes(), fixed)
        K, M = self.matrices
        r = certified_modes(K[free][:, free], M[free][:, free], k)
        P = np.zeros((self.n, r.Phi.shape[1]))
        P[free] = r.Phi
        size = float(abs(K).max()) / float(abs(M).max())
        lam = np.where(np.abs(r.lam) <= 1e-9 * size, 0.0, r.lam)
        return CavityModes(np.sqrt(np.maximum(lam, 0.0)) / (2.0 * np.pi), P, r)

    def system(self, frequency: float) -> tuple[dict[str, Any], np.ndarray, np.ndarray, np.ndarray]:
        """The matrix at one ``frequency`` by its origin, ∮ v_n N dS + Σ Q N of all walls and sources, the unknowns that
        are given, and p (n,) with their values."""
        if not frequency > 0.0:
            raise ValueError("a frequency > 0 is required")
        omega = 2.0 * np.pi * float(frequency)
        late = self.lag(frequency)
        if late > 10.0:
            warnings.warn(f"at {frequency:g} Hz the waves are about {late:.0f} degrees out of step after they have "
                          "crossed the mesh: smaller or quadratic cells", ValidityWarning, stacklevel=3)
        K, M = self.matrices
        loss = np.unique(self.loss)
        if len(loss) > 1:                                                # every fluid with its own loss
            soft = np.array(1.0 / (self.rho * self.c ** 2 * (1.0 + 1j * self.loss)))
            if self.layer is not None:
                soft[self.layer.cells] = 0.0
            Mc = self.problem.capacity(soft.real) + 1j * self.problem.capacity(soft.imag)
        else:
            Mc = M / (1.0 + 1j * loss[0]) if loss[0] > 0.0 else M
        parts: dict[str, Any] = {"fluid": K - omega ** 2 * Mc}
        for w in self.linings:
            parts[w.name] = (1j * omega / self._resistance(w, omega)) * w.B
        layer = self._absorbing(omega)
        if layer is not None:
            parts["layer"] = layer
        b = np.sum([np.zeros(self.n, complex), *(m.b for m in self.movers),
                    *(q * N for _, _, q, N in self.sources)], axis=0)
        p, fixed = np.zeros(self.n, complex), np.zeros(self.n, bool)
        for nodes, v in self._given:
            fixed[nodes], p[nodes] = True, v
        return parts, b, np.flatnonzero(fixed), p

    @staticmethod
    def _resistance(w: _Lining, omega: float) -> complex:
        """Z of a lining, looked at."""
        z = complex(w.Z(omega))
        if not (np.isfinite(z) and z != 0.0) or z.real < -1e-12 * abs(z):
            raise ModelError(f"{w.name}: an impedance has to be finite, not zero and with a real part >= 0, got "
                             f"{z:.4g} at {omega / (2.0 * np.pi):g} Hz; for a soft wall give the pressure 0")
        return z

    def at(self, frequency: float) -> SoundField:
        """The field at one ``frequency`` [1/time]."""
        if not (self.movers or self.sources or any(v != 0.0 for _, v in self._given)):
            raise ModelError("nothing makes a sound: a moving wall, a source or a given pressure is needed")
        parts, b, fixed, p = self.system(frequency)
        A = sp.csr_matrix(sum(parts.values()))
        free = np.setdiff1d(self.mesh.used_nodes(), fixed)
        rhs = 2j * np.pi * frequency * b[free] - A[free][:, fixed] @ p[fixed]
        F = A[free][:, free]
        s = LinearSolver(F, "complex_symmetric" if np.iscomplexobj(F) else "symmetric_indefinite", "direct").solve(rhs)
        p[free] = s.x
        return SoundField(self, float(frequency), p, parts, A, fixed, s.report)

    def sweep(self, frequencies: Sequence[float]) -> list[SoundField]:
        """The fields at several frequencies."""
        return [self.at(float(f)) for f in frequencies]


@dataclass(eq=False)
class CavityModes:
    """Natural ``frequencies`` [1/time] ascending, their ``shapes`` (nodes, modes), and the proof of the count."""

    frequencies: np.ndarray
    shapes: np.ndarray
    proof: CertifiedModes


@dataclass(eq=False)
class SoundField:
    """The complex peak pressure ``p`` at the nodes for one ``frequency``. ``parts``: the matrix by its origin."""

    model: SoundModel
    frequency: float
    p: np.ndarray
    parts: dict[str, Any]
    A: sp.csr_matrix
    fixed: np.ndarray
    report: LinearReport

    @property
    def omega(self) -> float:
        return 2.0 * np.pi * self.frequency

    def pressure(self, points: Any) -> np.ndarray:
        """Complex pressure at ``points`` (n, dim) inside the mesh."""
        at = self._found(points)
        return np.asarray(interpolate(self.model.mesh, self.p.real, at) + 1j * interpolate(
            self.model.mesh, self.p.imag, at)).reshape(-1)

    def _found(self, points: Any) -> Any:
        at = locate(self.model.mesh, np.asarray(points, float).reshape(-1, self.model.mesh.dim))
        if (at.cell < 0).any():
            raise ModelError(f"{int((at.cell < 0).sum())} point(s) lie outside the fluid; beyond() goes further")
        return at

    def velocity(self, points: Any) -> np.ndarray:
        """Complex velocity (n, dim) of the fluid, −∇p/(iωρ), from the cell that holds the point."""
        m = self.model
        at = self._found(points)
        X, dN = m.mesh.cell_points(at.cell), m.mesh.ref.grad(at.xi)
        J = np.einsum("nai,naj->nij", X, dN)
        g = np.einsum("naj,nji,na->ni", dN, np.linalg.inv(J), self.p[m.mesh.cells[at.cell]])
        return np.asarray(-g / (1j * self.omega * m.rho[at.cell])[:, None])

    def intensity(self, points: Any) -> np.ndarray:
        """Mean power per area (n, dim) that flows there, ½ Re(p v*)."""
        return np.asarray(0.5 * np.real(self.pressure(points)[:, None] * np.conj(self.velocity(points))))

    def level(self, points: Any, reference: float = HEARING) -> np.ndarray:
        """Sound pressure level in decibels (:func:`sound_level`)."""
        return sound_level(self.pressure(points), reference)

    def power(self) -> dict[str, float]:
        """Mean power by its way: what walls and sources put in is positive, what linings, the fluid and the open take
        negative; ``rest`` is their sum. A wall that is driven by the sound of another one takes power."""
        out: dict[str, float] = {}
        for name, b in [*((m.name, m.b) for m in self.model.movers),
                        *((n, q * N) for n, _, q, N in self.model.sources)]:
            out[name] = 0.5 * float(np.real(np.vdot(b, self.p)))
        if any(v != 0.0 for _, v in self.model._given):
            driven = np.sum([np.zeros(self.model.n, complex), *(m.b for m in self.model.movers),
                             *(q * N for _, _, q, N in self.model.sources)], axis=0)
            flow = (self.A[self.fixed] @ self.p - 1j * self.omega * driven[self.fixed]) / (1j * self.omega)
            out["given pressure"] = 0.5 * float(np.real(np.vdot(flow, self.p[self.fixed])))
        for name, part in self.parts.items():
            if np.iscomplexobj(part):
                out[name] = -0.5 / self.omega * float(np.imag(np.vdot(self.p, part @ self.p)))
        out["rest"] = math.fsum(out.values())
        return out

    def beyond(self, points: Any, where: Where | None = None, rigid_planes: Sequence[tuple[int, float]] = (),
               turns: int = 64) -> np.ndarray:
        """Complex pressure at ``points`` outside the mesh from the surface of the body (module notes). ``where``: its
        faces; default all but the end of the layer and open borders. ``rigid_planes``: pairs (axis, position) of walls
        without end, whose mirror images are added. A body of revolution: points in space (n, 3) or in its half plane,
        with ``turns`` places around the axis."""
        m = self.model
        prob, dim = m.problem, m.mesh.dim
        if where is None:
            f = m.mesh.boundary_facets()
            shut = np.isin(m.mesh.facet_nodes(f), self.fixed).all(axis=1)
            gone = np.concatenate([np.zeros((0, 2), np.int64), *(w.facets for w in m.linings)])
            shut |= np.isin(f[:, 0] * 64 + f[:, 1], gone[:, 0] * 64 + gone[:, 1])
            on_plane = np.zeros(len(f), bool)
            for axis, at in rigid_planes:
                on_plane |= (np.abs(m.mesh.points[m.mesh.facet_nodes(f)][..., axis] - at) < 1e-9 * np.ptp(
                    m.mesh.points)).all(axis=1)
            f = f[~shut & ~on_plane]
        else:
            f = m.facets(where)
        fg, f = prob.facet_geometry(f, flat=True)
        rho, c = m._at_wall(f)
        k = self.omega / c
        p = np.einsum("qa,fa->fq", fg.N, self.p[m.mesh.facet_nodes(f)])
        v = np.zeros(p.shape, complex)                                                             # into the fluid
        code = f[:, 0] * 64 + f[:, 1]
        for w in m.movers:
            on = np.isin(code, w.facets[:, 0] * 64 + w.facets[:, 1])
            if on.any():
                v[on] += w.velocity(fg.x[on], fg.normal[on])
        for lining in m.linings:
            on = np.isin(code, lining.facets[:, 0] * 64 + lining.facets[:, 1])
            v[on] -= p[on] / complex(lining.Z(self.omega))
        slope = 1j * self.omega * rho * v                                                   # ∂p/∂n, n out of the fluid
        Y, N, dS = fg.x.reshape(-1, dim), fg.normal.reshape(-1, dim), fg.dS.reshape(-1)
        p, slope = p.reshape(-1), slope.reshape(-1)
        X = np.asarray(points, float)
        X = X.reshape(-1, X.shape[-1])
        if m.around:
            if X.shape[1] == 2:
                X = np.column_stack([X[:, 0], np.zeros(len(X)), X[:, 1]])
            a = 2.0 * np.pi * (np.arange(turns) + 0.5) / turns
            r = Y[:, 0]
            Y, N = (np.stack([np.outer(V[:, 0], np.cos(a)), np.outer(V[:, 0], np.sin(a)),
                              np.repeat(V[:, 1:2], turns, axis=1)], axis=-1).reshape(-1, 3) for V in (Y, N))
            dS = np.repeat(dS * r * 2.0 * np.pi / turns, turns)
            p, slope = np.repeat(p, turns), np.repeat(slope, turns)
            rigid_planes = [(2 if axis == 1 else axis, at) for axis, at in rigid_planes]
        flat = dim == 2 and not m.around
        total = np.zeros(len(X), complex)
        images = [(Y, N)]
        for axis, at in rigid_planes:
            more = []
            for y, n in images:
                y, n = y.copy(), n.copy()
                y[:, axis], n[:, axis] = 2.0 * at - y[:, axis], -n[:, axis]
                more.append((y, n))
            images += more
        for y, n in images:
            for s in range(0, len(X), 256):
                d = X[s:s + 256, None] - y[None]                                                        # from y to x
                R = np.linalg.norm(d, axis=-1)
                if R.min() < 1e-9 * np.ptp(Y):
                    raise ModelError("beyond: a point lies on the body")
                if flat:
                    G, dG = -0.25j * hankel2(0, k * R), 0.25j * k * hankel2(1, k * R)
                else:
                    G = np.exp(-1j * k * R) / (4.0 * np.pi * R)
                    dG = -(1j * k + 1.0 / R) * G
                # ∂G/∂n_y = dG/dR · ∂R/∂n_y, ∂R/∂y = −d/R
                along = -np.einsum("xyi,yi->xy", d, n) / R
                total[s:s + 256] += (G * slope - p * dG * along) @ dS
        return total
