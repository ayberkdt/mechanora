"""A structure and the fluid beside it that move together: sound that shakes a panel, a panel that sends sound out, the
mass that a heavy fluid adds, in a cycle and in time.

**Equations.** u: displacements of the structure, p: pressure (:mod:`toporlogy.fem.mesh.acoustics`), both with e^{iωt};
n points out of the structure into the fluid. The fluid presses with −p n on the structure, the structure moves the
border of the fluid with the velocity iω u·n:

    (K_s − ω² M_s) u + A p = F ,        Aᵀ u + (K_f − ω² M_f + …) p/ω² = i b/ω ,        A = ∮ N_sᵀ n N_f dS .

The same A stands in both lines, so what the structure gives is what the fluid gets, for any pair of meshes: A is
integrated over the faces of the fluid, and the structure is asked for its motion at these points. The matrix is
symmetric. Structures are parts of any mesh, frames and shells, whatever
:func:`~toporlogy.fem.modal_analysis.structural_model` takes; their loss factor η makes K_s (1 + iη) of K_s.

**Natural frequencies of both together** (:meth:`WetStructure.modes`) of a closed cavity without losses. With

    D(σ) = [[K_s − σ M_s, A], [Aᵀ, (K_f − σ M_f)/σ]]

every eigenvalue σ = ω² makes D singular, and dD/dσ = −diag(M_s, K_f/σ²) is never positive: the eigenvalues of D only
fall while σ grows, and the number of negative ones is the number of natural frequencies below σ. So they are counted
here as well. Every closed piece of fluid brings one frequency zero, a constant pressure that the walls carry.

**In turns.** Two programs that know only their own half solve in turns: the structure under the last pressure, the
fluid for the last motion. That converges only while the fluid is light. For a fluid that cannot be compressed each
round multiplies the error by (added mass)/(mass of the structure + k Δt²/4), so no step in time is small enough for a
fluid that is heavier than the structure. The rounds are therefore put together so that the rest becomes smallest (the
method of generalised minimal residuals). When that does not reach its tolerance either, there is no answer but
:class:`NotCoupled`. The rest is the one of the pressure on the wet faces: a closed fluid answers a tiny error in the
motion with a large pressure. Both ways are there in a cycle (:meth:`WetStructure.in_turns`) and in time.

**In time** (:meth:`WetStructure.history`). With the time integral ψ of the pressure, p = dψ/dt,

    M_s ü + A ψ̇ + K_s u = F ,        M_f ψ̈ + B ψ̇/Z − Aᵀ u̇ + K_f ψ = ∮ v_n N dS ,

the two are tied by a skew matrix that does no work, and the trapezoidal rule keeps the energy to rounding. Walls with a
constant real Z take power; an impedance that depends on the frequency or a stretched layer has no law in time here.

**How much gets through.** :func:`transmission_loss`: 10 log₁₀(power that comes in / power that goes on). The
:func:`insertion_loss` compares the pressure at one place with and without the part; the two are the same only between
places that swallow all that reaches them. :func:`radiation_efficiency`: power over ρ c S ⟨v²⟩, which a large flat face
that moves as one has as 1. :func:`passage` puts the powers of many frequencies into one table; a band is the sum of the
powers in it, and only the sum is turned into decibels. The bands have the edges of base ten, f_m = 1000 · 10^(3x/(10b))
and f_m · 10^(±3/(20b)) for b bands in an octave.

Linear structure and linear sound; the fluid is at rest. Checks: ``docs/foundations/prereg/FD_A04_wet_structures.md``.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.linalg
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.fem.mesh.acoustics import HEARING, SoundField, SoundModel, _Mover
from toporlogy.fem.mesh.model import ElasticModel, ModelError, Where
from toporlogy.fem.mesh.mortar import nearest_on_facets
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.references import cite
from toporlogy.solvers.eigen_count import SpectrumCounter, certified_modes
from toporlogy.solvers.linear_system import LinearReport, LinearSolver, flexible_gmres

__all__ = ["NotCoupled", "Passage", "WetField", "WetHistory", "WetModes", "WetStructure", "directivity",
           "insertion_loss", "passage", "power_level", "radiation_efficiency", "transmission_loss"]


class NotCoupled(RuntimeError):
    """The rounds between structure and fluid did not reach their tolerance. ``rounds``: the rest after each."""

    def __init__(self, message: str, rounds: Sequence[float]) -> None:
        super().__init__(message)
        self.rounds = list(rounds)


def transmission_loss(coming: Any, going: Any) -> np.ndarray:
    """Decibels between the power that comes in and the power that goes on behind the part."""
    a, b = np.asarray(coming, float), np.asarray(going, float)
    if not ((a > 0.0).all() and (b > 0.0).all()):
        raise ValueError("transmission_loss: powers > 0 are required")
    return np.asarray(10.0 * np.log10(a / b))


def insertion_loss(without: Any, with_: Any) -> np.ndarray:
    """Decibels between the pressures (or velocities) at the same places without and with the part."""
    return np.asarray(20.0 * np.log10(np.abs(np.asarray(without)) / np.abs(np.asarray(with_))))


def power_level(watts: Any, reference: float = 1e-12) -> np.ndarray:
    """Sound power level in decibels, of a power in the unit of ``reference`` (one picowatt)."""
    return np.asarray(10.0 * np.log10(np.asarray(watts, float) / reference))


def directivity(pressures: Any) -> np.ndarray:
    """Decibels of the pressures on a circle or ball far away against the largest one."""
    p = np.abs(np.asarray(pressures))
    return np.asarray(20.0 * np.log10(np.maximum(p, 1e-300) / p.max()))


def radiation_efficiency(power: float, rho: float, c: float, area: float, mean_square: float) -> float:
    """W/(ρ c S ⟨v²⟩) with ⟨v²⟩ the mean over the face and the cycle of the velocity across it."""
    return power / (rho * c * area * mean_square)


def _together(once: Callable[[np.ndarray, bool], np.ndarray], n: int, dtype: Any, accelerate: bool, rtol: float,
              most: int, what: str, x0: np.ndarray | None = None) -> tuple[np.ndarray, list[float]]:
    """m = once(m, True) with once(m, True) = once(0, True) + once(m, False), and the rest after each round."""
    start = once(np.zeros(n, dtype), True)
    size = max(float(np.linalg.norm(start)), 0.0 if x0 is None else float(np.linalg.norm(x0)))
    if size == 0.0:
        return start, []
    m = start if x0 is None else x0
    if accelerate:
        op = spla.LinearOperator((n, n), matvec=lambda v: v - once(np.asarray(v).reshape(-1), False), dtype=dtype)
        m, _, _, _, rounds = flexible_gmres(op, start, None, 0.1 * rtol, min(most, n), most, m)
    else:
        rounds = []
        for _ in range(most):
            new = once(m, True)
            rounds.append(float(np.linalg.norm(new - m)) / size)
            m = new
            if rounds[-1] <= rtol or not np.isfinite(rounds[-1]):
                break
            if len(rounds) > 10 and rounds[-1] > 0.99 * rounds[-10]:                                  # it does not fall
                break
    ok = bool(np.isfinite(m).all())
    rest = float(np.linalg.norm(once(m, True) - m)) / size if ok else math.inf
    if not rest <= rtol:
        raise NotCoupled(f"structure and fluid do not come together {what}: the rest is {rest:.1e} after "
                         f"{len(rounds)} rounds, asked are {rtol:.0e}" + (
                             "" if accelerate else "; the fluid is too heavy for plain rounds"), rounds)
    return m, rounds


def _alike_all_around(part: ElasticModel) -> StructuralModel:
    """A body of revolution, for motions that are the same all the way around."""
    if part.contacts:
        raise ModelError("a part with faces that touch does not swing linearly; tie them or leave them out")
    red = part.reduce(["load"])
    M = sp.csr_matrix(part.mass())
    if not abs(M).max() > 0.0:
        raise ModelError("the structure has no mass")
    return StructuralModel(sp.csr_matrix(red.reduce_matrix(sp.csr_matrix(part.stiffness()))),
                           sp.csr_matrix(red.reduce_matrix(M)), M, red.masters, part.mesh.points, 2,
                           follow=None if red.pure_selection else sp.csr_matrix(red.T))


class _AtOnce:
    """Solves [[S, A], [Aᵀ, Q]] with one factorization. The rows of a metal and of a gas differ by a factor of 10¹⁵ and
    are brought to the same size first. ``fine``: twice the answer is corrected by a residual with more digits (where
    the machine has them, 80 bits): a stiff body on a soft spring in water leaves the pressure six digits otherwise."""

    def __init__(self, S: Any, A: Any, Q: Any) -> None:
        H = sp.csr_matrix(sp.bmat([[S, A], [A.T, Q]], format="csr"))
        self.d = 1.0 / np.sqrt(np.maximum(abs(H).max(axis=1).toarray().ravel(), 1e-300))
        self.H = sp.csr_matrix(sp.diags(self.d) @ H @ sp.diags(self.d))
        self.n = H.shape[0]
        self.solver = LinearSolver(self.H, "complex_symmetric" if np.iscomplexobj(H) else "symmetric_indefinite",
                                   "direct")

    def solve(self, b: np.ndarray, fine: bool = False) -> tuple[np.ndarray, LinearReport]:
        r = self.solver.solve(self.d * b)
        x = r.x
        if fine:
            wide: Any = np.clongdouble if np.iscomplexobj(x) else np.longdouble
            H, y, right = self.H.astype(wide), x.astype(wide), (self.d * b).astype(wide)
            for _ in range(2):
                y = y + self.solver.solve((right - H @ y).astype(x.dtype)).x
            x = y.astype(x.dtype)
        return np.asarray(self.d * x), r.report

    def below_zero(self) -> int:
        """How many eigenvalues are negative."""
        return SpectrumCounter(self.H, sp.identity(self.n, format="csr")).below(0.0)


@dataclass(frozen=True, eq=False)
class _Joint:
    name: str
    facets: np.ndarray                                                                                   # of the fluid
    A: sp.csr_matrix                                                                       # (unknowns, nodes of fluid)
    area: float
    motion: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]                # (u, points, normals) → u · n


@cite("wittrick_williams_1971", note="frequencies counted by the negative eigenvalues of a matrix that depends on them")
@cite("causin_2005", note="why rounds fail for a heavy fluid")
class WetStructure:
    """``structure`` (an :class:`~toporlogy.fem.mesh.model.ElasticModel`, a frame, a shell or a
    :class:`~toporlogy.fem.modal_analysis.StructuralModel`) and the ``fluid`` beside it (module notes). ``loss``: loss
    factor η of the structure. :meth:`join` says where they touch."""

    not_the_model = ("s",)                                         # made of the structure, for a design of its sections

    def __init__(self, structure: Any, fluid: SoundModel, loss: float = 0.0) -> None:
        if not 0.0 <= loss < 1.0:
            raise ValueError("a loss factor 0 <= loss < 1 is required")
        self.part, self.fluid, self.loss = structure, fluid, float(loss)
        self.s = structure if isinstance(structure, StructuralModel) else _alike_all_around(structure) if getattr(
            structure, "around", False) else structural_model(structure)
        if self.s.nodes.shape[1] != fluid.mesh.dim:
            raise ModelError(f"the structure lies in {self.s.nodes.shape[1]} dimensions, the fluid in "
                             f"{fluid.mesh.dim}")
        if fluid.around != bool(getattr(structure, "around", False)):
            raise ModelError("structure and fluid are both bodies of revolution, or none of them is")
        if isinstance(structure, ElasticModel) and fluid.mesh.dim == 2 and structure.thickness != fluid.thickness:
            raise ModelError(f"the structure is {structure.thickness:g} thick, the fluid {fluid.thickness:g}")
        self.joints: list[_Joint] = []

    def join(self, beside: Where, wet: Any, name: str | None = None, reach: float = 0.05) -> None:
        """The faces ``beside`` of the fluid lie on the face ``wet`` of the structure: a face of an ElasticModel, or a
        pair (facet element, (faces, nodes) numbers) for others. They may have other meshes and stand up to ``reach``
        times the size of a face apart (half the thickness of a shell)."""
        s, f = self.s, self.fluid.facets(beside)
        if isinstance(wet, tuple):
            kind, faces = str(wet[0]), np.asarray(wet[1], np.int64)
        elif isinstance(self.part, ElasticModel):
            m = self.part.mesh
            assert m.ref.facet_element is not None
            kind, faces = m.ref.facet_element, m.facet_nodes(self.part.facets(wet))
        else:
            raise ModelError("join: for this structure the wet faces are a pair (facet element, numbers of the nodes)")
        X, dim, per = s.nodes, self.fluid.mesh.dim, s.per_node
        prob = self.fluid.problem

        def on(points: np.ndarray, normals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            """Unknowns (points, k · dim) and weights of u · n at points on the face, n out of the structure."""
            which, N, d, size = nearest_on_facets(kind, X[faces], points)
            if (d > reach * size).any():
                raise ModelError(f"{name}: the faces of fluid and structure are up to {d.max():.3g} apart, more than "
                                 f"{reach:g} times the size of a face")
            rows = (per * faces[which][:, :, None] + np.arange(dim)).reshape(len(points), -1)
            return rows, (N[:, :, None] * -normals[:, None, :]).reshape(len(points), -1)
        name = name or (beside if isinstance(beside, str) else f"structure {len(self.joints) + 1}")
        if name in [j.name for j in self.joints]:
            raise ModelError(f"two joints have the name {name!r}")
        degree = 2 * max(self.fluid.mesh.ref.degree, 2) + 2
        fg, f = prob.facet_geometry(f, degree)
        rows, vals = on(fg.x.reshape(-1, dim), fg.normal.reshape(-1, dim))
        w = (fg.dS * (self.fluid.thickness if dim == 2 else 1.0)).reshape(-1)
        nodes = np.repeat(self.fluid.mesh.facet_nodes(f), fg.x.shape[1], axis=0)                      # (points, k_f)
        Nf = np.tile(fg.N, (len(f), 1))
        data = w[:, None, None] * vals[:, :, None] * Nf[:, None, :]
        r = np.broadcast_to(rows[:, :, None], data.shape)
        c = np.broadcast_to(nodes[:, None, :], data.shape)
        A = sp.csr_matrix(sp.coo_matrix((data.ravel(), (r.ravel(), c.ravel())), shape=(s.ndof, self.fluid.n)))

        def motion(u: np.ndarray, points: np.ndarray, normals: np.ndarray) -> np.ndarray:
            rows, vals = on(points, normals)
            return np.asarray(np.einsum("pk,pk->p", u[rows], vals))
        self.joints.append(_Joint(name, f, A, float(w.sum()), motion))

    # ------------------------------------------------------------------ pieces
    def _tie(self) -> sp.csr_matrix:
        """A on the free unknowns of the structure."""
        if not self.joints:
            raise ModelError("structure and fluid touch nowhere: join() says where")
        A = sum((j.A for j in self.joints[1:]), self.joints[0].A)
        return sp.csr_matrix(A[self.s.free] if self.s.follow is None else sp.csr_matrix(self.s.follow).T @ A)

    def _force(self, force: Any) -> np.ndarray:
        """Forces on the free unknowns: a load case of the part, forces on all unknowns, or None."""
        if force is None:
            return np.zeros(len(self.s.free), complex)
        if isinstance(force, str):
            names, F = self.part.loads()
            if force not in names:
                raise ModelError(f"no load case {force!r}; the part has {', '.join(names)}")
            force = F[:, names.index(force)]
        f = np.asarray(force)
        if f.shape != (self.s.ndof,):
            raise ModelError(f"force: {self.s.ndof} numbers, one for every unknown, got the shape {f.shape}")
        return np.asarray(self.s.on_free(f), complex)

    def _halves(self, frequency: float) -> tuple[Any, ...]:
        omega = 2.0 * np.pi * float(frequency)
        parts, b, fixed, given = self.fluid.system(frequency)
        Q = sp.csr_matrix(sum(parts.values()))
        free = np.setdiff1d(self.fluid.mesh.used_nodes(), fixed)
        S = sp.csr_matrix(self.s.K * (1.0 + 1j * self.loss) if self.loss else self.s.K) - omega ** 2 * self.s.M
        A = self._tie()
        g = 1j * omega * b - Q[:, fixed] @ given[fixed]
        return omega, parts, Q, free, fixed, given, sp.csr_matrix(S), A, g

    # ------------------------------------------------------------------ answers
    def at(self, frequency: float, force: Any = None) -> WetField:
        """Both together at one ``frequency``. ``force``: the name of a load case of the part, or forces on all
        unknowns of the structure (complex peak values)."""
        omega, parts, Q, free, fixed, given, S, A, g = self._halves(frequency)
        F = self._force(force)
        if not (np.any(F) or np.any(g[free]) or np.any(given)):
            raise ModelError("nothing moves the structure or makes a sound")
        Af, n = A[:, free], S.shape[0]
        x, report = _AtOnce(S, Af, Q[free][:, free] / omega ** 2).solve(
            np.concatenate([F - A[:, fixed] @ given[fixed], g[free] / omega ** 2]), fine=True)
        p = given.copy()
        p[free] = x[n:]
        return self._field(frequency, parts, Q, fixed, p, x[:n], F, report)

    def _field(self, frequency: float, parts: dict[str, Any], Q: Any, fixed: np.ndarray, p: np.ndarray,
               z: np.ndarray, F: np.ndarray, report: LinearReport, rounds: Sequence[float] = ()) -> WetField:
        """The answer with the wet faces as walls that move the fluid."""
        omega, u = 2.0 * np.pi * float(frequency), self.s.on_all(z)
        fluid = copy.copy(self.fluid)
        fluid.movers = list(self.fluid.movers)
        for j in self.joints:
            def into(x: np.ndarray, normal: np.ndarray, j: _Joint = j) -> np.ndarray:
                d = x.shape[-1]
                return np.asarray(1j * omega * j.motion(u, x.reshape(-1, d), normal.reshape(-1, d))).reshape(
                    x.shape[:-1])
            fluid.movers.append(_Mover(j.name, j.facets, into, np.asarray(1j * omega * (j.A.T @ u))))
        sound = SoundField(fluid, float(frequency), p, parts, Q, fixed, report)
        return WetField(self, float(frequency), u, z, F, sound, list(rounds))

    def in_turns(self, frequency: float, force: Any = None, accelerate: bool = True, rtol: float = 1e-8,
                 most: int = 200) -> WetField:
        """The same by rounds between two solvers that know only their half (module notes); ``accelerate=False``: plain
        rounds. :class:`NotCoupled` when ``rtol`` is not reached in ``most`` rounds."""
        omega, parts, Q, free, fixed, given, S, A, g = self._halves(frequency)
        F, Af = self._force(force), A[:, free]
        inner = sp.csr_matrix(Q[free][:, free])
        own, other = (LinearSolver(m, "complex_symmetric" if np.iscomplexobj(m) else "symmetric_indefinite", "direct")
                      for m in (S, inner))
        wet = np.flatnonzero(np.asarray(abs(Af).sum(axis=0)).ravel())
        F0, Aw = F - A[:, fixed] @ given[fixed], Af[:, wet]

        def motion(q: np.ndarray, driven: bool) -> np.ndarray:
            """The structure under the pressure ``q`` on the wet nodes."""
            return np.asarray(own.solve((F0 if driven else 0.0) - Aw @ q).x)

        def load(z: np.ndarray, driven: bool) -> np.ndarray:
            return np.asarray((g[free] if driven else 0.0) - omega ** 2 * (Af.T @ z))

        def once(q: np.ndarray, driven: bool) -> np.ndarray:
            return np.asarray(other.solve(load(motion(q, driven), driven)).x[wet])
        q, rounds = _together(once, len(wet), complex, accelerate, rtol, most, f"at {frequency:g} Hz")
        z = motion(q, True)
        r = other.solve(load(z, True))
        p = given.copy()
        p[free] = r.x
        return self._field(frequency, parts, Q, fixed, p, z, F, r.report, rounds)

    def modes(self, k: int = 6, near: float | None = None) -> WetModes:
        """The ``k`` lowest natural frequencies above zero of both together, counted (module notes). ``near``: a
        frequency > 0 below which none is expected, default a tenth of the lowest one of the two halves alone."""
        f = self.fluid
        if f.linings or f.layer is not None:
            raise ModelError("natural frequencies are those of a closed fluid without linings and layers")
        fixed = np.unique(np.concatenate([np.zeros(0, np.int64), *(n for n, _ in f._given)]))
        free = np.setdiff1d(f.mesh.used_nodes(), fixed)
        Kf, Mf = (m[free][:, free] for m in f.matrices)
        A, Ks, Ms = self._tie()[:, free], self.s.K, self.s.M
        if near is None:
            near = 0.1 * math.sqrt(min(self._lowest(Ks, Ms), self._lowest(Kf, Mf))) / (2.0 * np.pi)
        s0 = (2.0 * np.pi * near) ** 2
        n = Ks.shape[0]
        # (K + s0 M)⁻¹ M with both lines made symmetric: the second one times −1/s0
        H = _AtOnce(Ks + s0 * Ms, A, -(Kf + s0 * Mf) / s0)
        # Metres and pascals differ by many powers of ten, and the Krylov space is orthogonal in the numbers it sees:
        # they are measured by the kinetic energy at s0 and by the energy of the compressed fluid, both of one size
        size = np.sqrt(np.concatenate([s0 * Ms.diagonal(), Mf.diagonal()]))

        def back(x: np.ndarray) -> np.ndarray:
            x = np.asarray(x).reshape(-1) / size
            top, low = Ms @ x[:n], Mf @ x[n:] - A.T @ x[:n]
            return H.solve(np.concatenate([top, -low / s0]))[0] * size
        want = min(k + 6, H.n - 2)
        while True:
            mu, V = spla.eigs(spla.LinearOperator((H.n, H.n), matvec=back, dtype=float), k=want, which="LM",
                              v0=np.random.default_rng(0).standard_normal(H.n))
            lam, V = 1.0 / mu - s0, V / size[:, None]
            order = np.argsort(lam.real)
            lam, V = lam[order], V[:, order]
            on = lam.real > 0.01 * s0
            if on.sum() > k or want >= H.n - 2:
                break
            want = min(2 * want, H.n - 2)
        found, V = lam[on], V[:, on]
        zero = int((~on).sum())
        if np.abs(found[:k].imag).max(initial=0.0) > 1e-6 * found[:k].real.max():
            raise RuntimeError("the frequencies of structure and fluid together came out complex")
        w2 = found.real
        # the count: one place in the gap behind the last one, or behind the group that it belongs to
        last = k
        while last < len(w2) and w2[last] - w2[last - 1] < 1e-5 * w2[last]:
            last += 1
        sigma = 0.5 * (w2[last - 1] + w2[last]) if last < len(w2) else 1.001 * w2[last - 1]
        counted = _AtOnce(Ks - sigma * Ms, A, (Kf - sigma * Mf) / sigma).below_zero()
        if counted != last + zero:
            raise RuntimeError(f"{last + zero} frequencies of structure and fluid together were found below "
                               f"{math.sqrt(sigma) / (2.0 * np.pi):.6g} Hz, and there are {counted}")
        shapes = np.real(V[:, :last] / V[np.abs(V[:, :last]).argmax(axis=0), np.arange(last)])
        P = np.zeros((f.n, last))
        P[free] = shapes[n:]
        return WetModes(np.sqrt(w2[:last]) / (2.0 * np.pi), self.s.on_all(shapes[:n]), P, zero,
                        math.sqrt(sigma) / (2.0 * np.pi))

    @staticmethod
    def _lowest(K: Any, M: Any) -> float:
        """The lowest eigenvalue that is not zero."""
        n, k = K.shape[0], 8
        size = float(abs(K).max()) / float(abs(M).max())
        while True:
            lam = np.asarray(scipy.linalg.eigh(K.toarray(), M.toarray(), eigvals_only=True) if k > n - 2 else
                             certified_modes(K, M, k).lam)
            on = lam[lam > 1e-11 * size]
            if len(on):
                return float(on[0])
            if k > n - 2:
                raise ModelError("one of the two halves has no natural frequency but zero")
            k *= 4

    def history(self, force: Callable[[float], Any] | Any, dt: float, steps: int,
                watch: Callable[[np.ndarray, np.ndarray, np.ndarray], Any] | None = None,
                walls: Callable[[float], float] | None = None, rounds: str | None = None, rtol: float = 1e-8,
                most: int = 100) -> WetHistory:
        """From rest in time with the trapezoidal rule (module notes). ``force``: a load case or a function of time
        with the forces on all unknowns; ``walls``: factor of the velocities of the moving walls and sources over time;
        ``watch(u, v, p)`` is kept at every time. ``rounds``: None solves both at once, "accelerated" or "plain" in
        turns in every step, to ``rtol`` in at most ``most`` rounds, else :class:`NotCoupled`."""
        if not (dt > 0.0 and steps >= 1):
            raise ValueError("dt > 0 and at least one step are required")
        if rounds not in (None, "accelerated", "plain"):
            raise ValueError("rounds: None, accelerated or plain")
        f = self.fluid
        if f.layer is not None or (f.loss > 0.0).any() or any(v != 0.0 for _, v in f._given):
            raise ModelError("in time: no stretched layer, no loss in the fluid and no given pressure but zero")
        if self.loss:
            raise ModelError("a loss factor belongs to vibrations in a cycle; in time give the structure none")
        C = sp.csr_matrix((f.n, f.n))
        for wall in f.linings:
            z = [complex(wall.Z(x)) for x in (1.0, 1e3, 1e6)]
            if max(abs(v - z[0]) for v in z) > 1e-9 * abs(z[0]) or abs(z[0].imag) > 1e-12 * abs(z[0]) or z[0].real <= 0:
                raise ModelError(f"{wall.name}: in time an impedance has to be the same real number > 0 at all "
                                 "frequencies")
            C = C + wall.B / z[0].real
        fixed = np.unique(np.concatenate([np.zeros(0, np.int64), *(n for n, _ in f._given)]))
        free = np.setdiff1d(f.mesh.used_nodes(), fixed)
        Kf, Mf = (m[free][:, free] for m in f.matrices)
        A, Cf, Ks, Ms = self._tie()[:, free], C[free][:, free], self.s.K, self.s.M
        n = Ks.shape[0]
        b = np.real(np.sum([np.zeros(f.n, complex), *(m.b for m in f.movers), *(q * N for _, _, q, N in f.sources)],
                           axis=0))[free]
        same = None if callable(force) else np.real(self._force(force))

        def push(t: float) -> tuple[np.ndarray, np.ndarray]:
            return (np.real(self._force(force(t))) if same is None else same,
                    b * (1.0 if walls is None else float(walls(t))))
        top = sp.csr_matrix(2.0 / dt * Ms + 0.5 * dt * Ks)
        low = sp.csr_matrix(2.0 / dt * Mf + Cf + 0.5 * dt * Kf)
        out = WetHistory(dt * np.arange(steps + 1), [], np.zeros((steps + 1, 4)))
        if rounds is None:
            both = _AtOnce(top, A, -low)

            def step(r: np.ndarray, q: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
                x = both.solve(np.concatenate([r, -q]))[0]
                return x[:n], x[n:]
        else:
            own, other = LinearSolver(top, "spd", "direct"), LinearSolver(low, "spd", "direct")
            wet = np.flatnonzero(np.asarray(abs(A).sum(axis=0)).ravel())
            Aw, last = A[:, wet], [np.zeros(len(wet))]

            def step(r: np.ndarray, q: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
                def solid(p: np.ndarray, driven: bool) -> np.ndarray:
                    return np.asarray(own.solve((r if driven else 0.0) - Aw @ p).x)

                def fluid(v: np.ndarray, driven: bool) -> np.ndarray:
                    return np.asarray(other.solve((q if driven else 0.0) + A.T @ v).x)

                def once(p: np.ndarray, driven: bool) -> np.ndarray:
                    return np.asarray(fluid(solid(p, driven), driven)[wet])
                last[0], log = _together(once, len(wet), float, rounds == "accelerated", rtol, most,
                                         f"in step {k}, t = {k * dt:g}", last[0])
                out.rounds.append(log)
                v = solid(last[0], True)
                return v, fluid(v, True)
        u, v, a, p = np.zeros(n), np.zeros(n), np.zeros(len(free)), np.zeros(len(free))              # a: ψ, p = dψ/dt
        F, w = push(0.0)

        def seen(k: int) -> None:
            out.energy[k, :2] = (0.5 * float(v @ (Ms @ v) + u @ (Ks @ u)), 0.5 * float(p @ (Mf @ p) + a @ (Kf @ a)))
            if watch is not None:
                whole = np.zeros(f.n)
                whole[free] = p
                out.watched.append(watch(self.s.on_all(u), self.s.on_all(v), whole))
        seen(0)
        for k in range(1, steps + 1):
            F0, w0, (F, w) = F, w, push(k * dt)
            Fm, wm = 0.5 * (F0 + F), 0.5 * (w0 + w)
            r, q = Fm + 2.0 / dt * (Ms @ v) - Ks @ u, wm + 2.0 / dt * (Mf @ p) - Kf @ a
            vm, pm = step(r, q, k)                                                            # means over the step
            for at, rest, size in ((0, top @ vm + A @ pm - r, abs(top) @ abs(vm) + abs(A) @ abs(pm)),
                                   (1, low @ pm - A.T @ vm - q, abs(low) @ abs(pm) + abs(A.T) @ abs(vm))):
                out.residual[at] = max(out.residual[at], float(np.abs(rest).max() / max(size.max(), 1e-300)))
            u, a, v, p = u + dt * vm, a + dt * pm, 2.0 * vm - v, 2.0 * pm - p
            out.energy[k, 2] = out.energy[k - 1, 2] + dt * float(vm @ Fm + pm @ wm)
            out.energy[k, 3] = out.energy[k - 1, 3] + dt * float(pm @ (Cf @ pm))
            seen(k)
        return out


@dataclass(eq=False)
class WetModes:
    """Natural ``frequencies`` [1/time] of structure and fluid together, ascending, with the motion ``u`` (unknowns,
    modes) and the ``pressure`` (nodes, modes) of each, scaled to 1 at the largest unknown; ``zero``: frequencies zero
    beside them; ``counted_below``: up to here none is missing."""

    frequencies: np.ndarray
    u: np.ndarray
    pressure: np.ndarray
    zero: int
    counted_below: float


@dataclass(eq=False)
class WetHistory:
    """Times ``t``, what ``watch`` returned, and the ``energy`` (times, 4): in the structure, in the fluid, work of the
    forces and walls, taken by the linings. ``residual``: largest rest of the equations of the structure and of the
    fluid over the largest sum of their terms; ``rounds``: the rest after each round in turns, for every step."""

    t: np.ndarray
    watched: list[Any]
    energy: np.ndarray
    residual: list[float] = field(default_factory=lambda: [0.0, 0.0])
    rounds: list[list[float]] = field(default_factory=list)

    def gap(self) -> float:
        """Largest gap in the balance of the energy over the largest energy in it."""
        E = self.energy
        return float(np.abs(E[:, 0] + E[:, 1] + E[:, 3] - E[:, 2]).max() / np.abs(E).max())


@dataclass(eq=False)
class WetField:
    """Peak displacements ``u`` (unknowns of the structure) and the ``sound`` for one ``frequency``; ``rounds``: the
    rest after each round of :meth:`WetStructure.in_turns`."""

    model: WetStructure
    frequency: float
    u: np.ndarray
    z: np.ndarray
    F: np.ndarray
    sound: SoundField
    rounds: list[float] = field(default_factory=list)

    def power(self) -> dict[str, float]:
        """Mean power by its way, > 0 what comes in: ``force`` on the structure, its ``loss``, the ways of
        :meth:`~toporlogy.fem.mesh.acoustics.SoundField.power` without the wet faces, and the ``rest``."""
        omega = 2.0 * np.pi * self.frequency
        out = {"force": 0.5 * float(np.real(np.vdot(self.F, 1j * omega * self.z))),
               "loss": -0.5 * omega * self.model.loss * float(np.real(np.vdot(self.z, self.model.s.K @ self.z)))}
        wet = {j.name for j in self.model.joints}
        out |= {k: v for k, v in self.sound.power().items() if k != "rest" and k not in wet}
        out["rest"] = math.fsum(out.values())
        return out

    def crossing(self) -> dict[str, float]:
        """Mean power that goes from the structure into the fluid through each wet face."""
        w = self.sound.power()
        return {j.name: w[j.name] for j in self.model.joints}

    def mean_square_velocity(self, name: str | None = None) -> float:
        """Mean over a wet face and the cycle of the square of the velocity across it."""
        j = next(j for j in self.model.joints if name in (None, j.name))
        fg, _ = self.model.fluid.problem.facet_geometry(j.facets)
        d = fg.x.shape[-1]
        un = j.motion(self.u, fg.x.reshape(-1, d), fg.normal.reshape(-1, d))
        return float(0.5 * (2.0 * np.pi * self.frequency) ** 2 * (np.abs(un) ** 2 @ fg.dS.reshape(-1)) / fg.dS.sum())


# ---------------------------------------------------------------------------------------------------- over frequencies
@dataclass(eq=False)
class Passage:
    """What gets through a part, over ``frequency`` (n,): mean powers ``coming`` with the wave, going ``back``, going
    ``through``, ``taken`` on the way, and the ``rest`` of the balance; complex peak ``pressure`` (n, places) at the
    ``places``. ``about``: the model, its sizes and units."""

    frequency: np.ndarray
    coming: np.ndarray
    back: np.ndarray
    through: np.ndarray
    taken: np.ndarray
    rest: np.ndarray
    pressure: np.ndarray
    places: np.ndarray
    about: dict[str, Any]

    @property
    def loss(self) -> np.ndarray:
        """The transmission loss in decibels at every frequency."""
        return transmission_loss(self.coming, self.through)

    def bands(self, per_octave: int = 3) -> list[tuple[float, float]]:
        """(middle, transmission loss) of the bands that the frequencies cover, for a sound of the same strength at
        every frequency: powers are summed over the band, and the two sums are compared."""
        f, b = self.frequency, int(per_octave)
        if b < 1 or b % 2 == 0:
            raise ValueError("per_octave: an odd number of bands")
        out = []
        for x in range(math.ceil(b * math.log10(f[0] / 1000.0) / 0.3), math.floor(b * math.log10(f[-1] / 1000.0) / 0.3)
                       + 1):
            middle, half = 1000.0 * 10.0 ** (0.3 * x / b), 10.0 ** (0.15 / b)
            lo, hi = middle / half, middle * half
            inside = f[(f > lo) & (f < hi)]
            if lo < f[0] * (1.0 - 1e-9) or hi > f[-1] * (1.0 + 1e-9) or len(inside) < 3:
                continue
            g = np.concatenate([[lo], inside, [hi]])
            W = [float(np.sum(0.5 * np.diff(g) * (v[1:] + v[:-1]))) for v in (
                np.interp(g, f, self.coming), np.interp(g, f, self.through))]
            out.append((middle, float(transmission_loss(*W))))
        return out

    def table(self) -> str:
        """The powers, the loss and the levels as a Markdown table under a line for each entry of ``about``."""
        u = self.about["units"]
        head = [f"frequency [{u['frequency']}]", *(f"{k} [{u['power']}]" for k in ("coming", "back", "through",
                                                                                   "taken")), "loss [dB]",
                *(f"level {i + 1} [dB]" for i in range(len(self.places)))]
        level = 20.0 * np.log10(np.maximum(np.abs(self.pressure), 1e-300) / math.sqrt(2.0) / u["quiet"])
        rows = [[f"{f:g}", *(f"{v:.4g}" for v in w), f"{t:.2f}", *(f"{x:.1f}" for x in lv)] for f, w, t, lv in zip(
            self.frequency, zip(self.coming, self.back, self.through, self.taken, strict=True), self.loss, level,
            strict=True)]
        lines = [f"- {k}: {v}" for k, v in self.about.items() if k != "units"]
        lines += [f"- place {i + 1}: {', '.join(f'{x:g}' for x in p)}" for i, p in enumerate(self.places)]
        return "\n".join([*lines, "", "| " + " | ".join(head) + " |", "|" + "---|" * len(head),
                          *("| " + " | ".join(r) + " |" for r in rows)]) + "\n"


def passage(model: WetStructure | SoundModel, frequencies: Sequence[float], wave: str, coming: float, out: str,
            places: Any = None, units: dict[str, Any] | None = None) -> Passage:
    """:class:`Passage` through a part. ``wave``: name of the border where :meth:`SoundModel.plane_wave` brings the
    power ``coming``; ``out``: name of the open border behind the part; ``places``: points in the fluid (microphones).
    ``units``: names for ``frequency`` and ``power``, and ``quiet``, the pressure of 0 dB (Hz, W, 20 µPa)."""
    f = np.sort(np.asarray(frequencies, float).reshape(-1))
    fluid = model.fluid if isinstance(model, WetStructure) else model
    X = np.zeros((0, fluid.mesh.dim)) if places is None else np.asarray(places, float).reshape(-1, fluid.mesh.dim)
    W, P = np.zeros((len(f), 4)), np.zeros((len(f), len(X)), complex)
    for i, x in enumerate(f):
        r = model.at(float(x))
        field_, w = (r.sound, r.power()) if isinstance(r, WetField) else (r, r.power())
        if out not in w or wave not in w:
            raise ModelError(f"there are no borders {wave!r} and {out!r}; the model has {', '.join(w)}")
        net, through, rest = w[wave] + w[f"back of {wave}"], -w[out], w["rest"]
        W[i] = coming - net, through, net - through - rest, rest
        if W[i, 2] < -1e-9 * coming:
            raise RuntimeError(f"at {x:g} Hz the part gives power, {-W[i, 2]:.3g}, and nothing in the model can")
        if len(X):
            P[i] = field_.pressure(X)
    about = {"units": {"frequency": "Hz", "power": "W", "quiet": HEARING} | (units or {}),
             "fluid": "; ".join(f"density {a:g}, speed of sound {b:g}" for a, b in np.unique(
                 np.column_stack([fluid.rho, fluid.c]), axis=0)),
             "cells of the fluid": f"{fluid.mesh.n_cells} {fluid.mesh.element}, waves at most "
                                   f"{fluid.lag(float(f[-1])):.2g} degrees out of step",
             "structure": f"{len(model.s.free)} free unknowns, loss factor {model.loss:g}"
             if isinstance(model, WetStructure) else "none"}
    return Passage(f, np.full(len(f), float(coming)), W[:, 0], W[:, 1], W[:, 2], W[:, 3], P, X, about)
