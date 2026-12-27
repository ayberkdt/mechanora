"""At which load a brittle part breaks, how, and what is left of its stiffness on the way.

>>> b = Breaking(model, strength=3.0, energy=0.03, width=2.0)        # model: an ElasticModel with supports and loads
>>> r = b.run("pull")
>>> r.factor.max(), r.left[-1], r.crack[-1]

The material is elastic until it is pulled with its ``strength``; then a crack opens that carries less and less, along a
straight line, until it has taken the ``energy`` per area. The part finds the place of the crack by itself. Nothing of
this depends on the ``width`` ℓ over which the crack is drawn out in the mesh, as long as it is small beside the part
and beside E energy/strength²; that is what the cohesive form of the phase field is for
(:func:`toporlogy.core.phase_field.cohesive_degradation`).

**Equations.** A nodal damage d between 0 and 1 weakens the material by g(d). Equilibrium: div(g(d) C:ε) = 0 with the
loads λ F and moved supports λ u₀. Damage: d minimises ::

    ∫ g(d) λ² Y₁ dV + U(d),        U(d) = (energy/π) ∫ ((2d − d²)/ℓ + ℓ |∇d|²) dV,

among all fields that are nowhere below the damage so far, with Y₁ = ⟨σ₁⟩²/(2 E) of the largest principal stress of C:ε
under the unit load at the present damage: a crack begins where that stress reaches the strength, whatever acts in the
other directions. U is the energy that the crack has taken by its own account.

**Cracks that are there** (``cracks``) have the damage 1 on their faces and the profile of a crack around them. With a
slit in a whole material the first piece of a crack would take a fifth more load than it should.

**The load follows the crack.** Most brittle parts break at once when the load is put on, or even if they are pulled by
a stiff machine. So the load is not given: every step lets the crack take the energy ``step`` more, and the factor λ of
the loads that goes with it is an unknown like the damage. The path goes on where a machine could not follow it, down
to nothing, and its highest point is what the part carries.

**What a step does.** In turns: the displacements for the unit load at the present damage (one linear system; the
problem is linear at a given damage), then damage and λ² together, by Newton's method on the nodes that are free to
grow (:meth:`Breaking._grow`), until the stiffness of no place changes by more than ``tolerance`` of that of the whole
material. Turns that are stopped early are not a small error: the energy of the step is then spread over too much
material, and the part seems to carry a sixth more. So what a node lacks to balance is measured by its own volume, not
by that of the largest cell.

**What is left.** Unloading from any point goes straight back to zero with the stiffness of the damaged part:
``left`` is that stiffness against the loads over the one of the whole part. ``stored`` and ``dissipated`` are the
elastic energy and the work that did not come back; ``crack`` is U. The last two are the same for a crack that opens
(within 2 % in the examples). They differ if the steps are too large, or where material under pressure or shear gets
soft, whose work is not in U: at the edge of a support, say. So their ratio tells whether a path can be believed.

**Held faces.** Where a face is held in every direction or moved, nothing cracks: a grip does not let go, and a crack
along the edge of a mesh would take half of its energy only. On a plane of symmetry (a roller) that is right: there the
other half is the mirror image's.

**Mesh.** The damage is linear in every cell, also in cells with curved sides. Cells have to be small beside ℓ where the
crack goes and three times ℓ on both sides of it: ℓ/3 with quadratic displacements (T6, Q9, T10), ℓ/5 with linear ones,
which need more energy than the crack has where their cells lie askew to it. And ℓ has to be small beside the part.
:func:`until_it_breaks` breaks the part with a wide crack on an even mesh, looks where the crack went, halves the width
and the cells there, and starts again.

**Limits.** Small displacements. Material that was cracked is soft under pressure, too, so a crack that closes again is
not followed. A part much larger than E energy/strength² breaks at its sharpest corner like glass; then the mesh has to
be finer than one can pay for, and K (``cracks`` of an analysis file) is the better question. No dynamics: how fast the
rest goes, and how a crack branches, is not here.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

from toporlogy.core.phase_field import cohesive_degradation, crack_density
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelError
from toporlogy.fem.mesh.planar import SizeField
from toporlogy.fem.mesh.recovery import cell_size
from toporlogy.fem.mesh.sections import stress_tensor
from toporlogy.fem.mesh.reference import get
from toporlogy.references import cite

__all__ = ["Breaking", "BrokenPart", "until_it_breaks"]

_KEEP = 1e-6                                                       # stiffness that a broken material keeps


def _moves(value: Any) -> bool:
    return callable(value) or bool(np.any(np.asarray(value, float)))


@dataclass
class BrokenPart:
    """The path of a part until it is broken, one entry per step, the first one at the first damage: ``factor`` of the
    loads or of the way that supports are moved; ``load``: the same for loads, for moved supports the force that they
    need over the one at a factor of 1 in the whole part; ``left`` of the stiffness; ``moved``: the displacement that
    does work with the loads, their work at a factor of 1 being its unit; ``crack``: energy U that the crack has taken;
    ``stored`` and ``dissipated`` energy; ``damage`` (steps, nodes) and displacements ``u`` (steps, n) of the kept steps
    ``kept``. ``ended``: "broken" (``left`` below what was asked for), "steps" or "stuck" with the reason ``why``.
    ``turns``: linear systems solved; ``began``: the point where the damage grew most in the first step."""

    model: ElasticModel
    width: float
    factor: np.ndarray
    left: np.ndarray
    moved: np.ndarray
    crack: np.ndarray
    stored: np.ndarray
    dissipated: np.ndarray
    kept: list[int]
    damage: np.ndarray
    u: np.ndarray
    ended: str
    loaded: bool
    why: str = ""
    turns: int = 0
    began: np.ndarray | None = None
    rounds: list[tuple[int, float, float]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def load(self) -> np.ndarray:
        return self.factor if self.loaded else self.factor * self.left

    @property
    def peak(self) -> int:
        """The step with the largest load."""
        return int(np.argmax(self.load))

    @property
    def cells_over_width(self) -> float:
        """Size of the largest cells in the crack (damage above a tenth at the last kept step) over its width."""
        d = self.damage[-1][self.model.mesh.cells].max(axis=1)
        return float((cell_size(self.model.mesh)[d > 0.1] / self.width).max(initial=0.0))


@cite("wu_2017", note="the cohesive phase field; that the load follows the energy of the crack is the arc length of "
                      "this problem, derived here")
class Breaking:
    """The problem of one part (module notes): ``strength`` (force/length²), ``energy`` (force/length) and the
    ``width`` ℓ of the crack in the mesh. The model has one isotropic material of small strains. ``cracks``: names of
    cracks that were opened in the mesh (:func:`~toporlogy.fem.mesh.crack_front.open_crack`)."""

    def __init__(self, model: ElasticModel, strength: float, energy: float, width: float, cracks: Sequence[str] = ()
                 ) -> None:
        m, mesh = model, model.mesh
        if not all(math.isfinite(v) and v > 0.0 for v in (strength, energy, width)):
            raise ModelError("strength, energy and width are positive numbers")
        if len({(v.E, v.nu) for v in m.materials}) > 1 or any(v.D is not None for v in m.materials) or m.factor \
                is not None or m.problem.thin is not None or m.contacts or m.thermal or m.around:
            raise ModelError("a part that breaks is of one material that is the same in all directions, in ordinary "
                             "cells, without contact, temperature or an axis of revolution")
        self.model, self.E, self.nu = m, float(m.materials[0].E), float(m.materials[0].nu)
        self.strength, self.energy, self.width = float(strength), float(energy), float(width)
        long = self.E * self.energy / self.strength ** 2
        self.a1 = 4.0 * long / (math.pi * self.width)
        if self.a1 < 4.0:
            raise ModelError(f"the width {width:.3g} of the crack in the mesh is too large; it has to be small beside "
                             f"E energy / strength^2 = {long:.3g}, a tenth or less")
        self.density = crack_density("CZM")
        g = m.problem.geom
        line = get({"tri": "T3", "quad": "Q4", "tet": "T4", "hex": "H8"}[mesh.ref.cell])
        self.N = line.shape(g.rule.points)                                   # the damage is linear in every cell
        self.G = np.ascontiguousarray(np.swapaxes(np.einsum("qnk,eqki->eqni", line.grad(g.rule.points),
                                                            np.linalg.inv(g.J)), 2, 3))
        self.dV = g.dV * (m.thickness if m.dim == 2 else 1.0)
        self.B = kn.strain_matrix(g.dNdx)
        self.C = np.asarray(m.problem.D if np.ndim(m.problem.D) == 2 else m.problem.D[0], float)
        self.ne, self.nq = self.dV.shape
        self.NN = np.einsum("qn,qm->qnm", self.N, self.N).reshape(self.nq, -1)
        self.GG = kn.btcb(self.G, np.eye(m.dim), self.dV)
        self.cells = np.asarray(mesh.cells[:, :line.n_nodes], np.int64)
        self.pattern = Pattern(self.cells, (mesh.n_nodes, mesh.n_nodes))
        self.used = np.zeros(mesh.n_nodes, bool)
        self.used[np.unique(self.cells)] = True
        for a in m.acts:                                                        # what is gripped does not crack there
            if a.kind == "fix" and a.nodes is not None and (len(a.value[0]) == m.dim or _moves(a.value[1])):
                self.used[a.nodes] = False
        self.volume = assemble_vector(mesh.n_nodes, self.cells, self.dV @ self.N)
        self.turns = 0
        self.start = self._opened(np.unique(np.concatenate([mesh.facet_nodes(mesh.facet_sets[f"{k}_{q}"]).ravel()
                                                            for k in cracks for q in "ab"] or [np.zeros(0, int)])))

    # ------------------------------------------------------------------------------------------ the two halves
    def _equilibrium(self, d: np.ndarray, f: np.ndarray, u0: np.ndarray, red: Any
                     ) -> tuple[np.ndarray, float, np.ndarray]:
        """Displacements for a factor of 1 at the damage d, the work of that (twice the stored energy), and Y₁ (cells,
        points)."""
        m = self.model
        g = cohesive_degradation(d[self.cells] @ self.N.T, self.a1, _KEEP)[0]
        Ke = kn.btcb(self.B, g[..., None, None] * self.C, self.dV)
        K = self.model.problem.pattern.assemble(Ke)
        K.resize((m.n_total, m.n_total))
        S = m.springs_together()
        K = sp.csr_matrix(K if S is None else K + S)
        z = Factorization(red.reduce_matrix(K), "spd").solve(np.asarray(red.T.T @ (f - K @ u0)).ravel())
        u = np.asarray(red.T @ z).ravel() + u0
        e = np.einsum("eqkj,ej->eqk", self.B, u[:m.n][m.problem.cell_dofs])
        s = np.linalg.eigvalsh(stress_tensor(e @ self.C.T)[..., :m.dim, :m.dim])
        self.turns += 1
        return u, float(u @ (K @ u)), np.maximum(s[..., -1], 0.0) ** 2 / (2.0 * self.E)

    def _soft(self, d: np.ndarray) -> np.ndarray:
        """g at the nodes: a small damage takes much of the stiffness where ℓ is small."""
        return cohesive_degradation(d, self.a1, _KEEP)[0]

    def _push(self, d: np.ndarray, Y: np.ndarray) -> np.ndarray:
        """What a load with the factor 1 does to the nodes: ∫ N g′(d) Y₁ dV."""
        g1 = cohesive_degradation(d[self.cells] @ self.N.T, self.a1, _KEEP)[1]
        return assemble_vector(len(d), self.cells, (g1 * Y * self.dV) @ self.N)

    def crack_energy(self, d: np.ndarray, slope: bool = False) -> tuple[float, np.ndarray, np.ndarray]:
        """U(d), its derivative with respect to the nodes and w″ at the points."""
        c, dn = self.energy / self.density.c_w, d[self.cells]
        w, w1, w2 = self.density.w(dn @ self.N.T)
        grad = np.einsum("eqin,en->eqi", self.G, dn)
        U = float((c * (w / self.width + self.width * (grad ** 2).sum(axis=2)) * self.dV).sum())
        fe = (c / self.width * w1 * self.dV) @ self.N + 2.0 * c * self.width * np.einsum("enm,em->en", self.GG, dn)
        return U, assemble_vector(len(d), self.cells, fe), w2

    def _opened(self, nodes: np.ndarray) -> np.ndarray:
        """Damage of a part with cracks: 1 on their faces, and around them what takes the least energy."""
        d = np.zeros(self.model.mesh.n_nodes)
        if not len(nodes):
            return d
        held = np.zeros(len(d), bool)
        held[nodes] = True
        d[nodes] = 1.0
        c = self.energy / self.density.c_w
        x = np.linalg.norm(self.model.mesh.points[:, None] - self.model.mesh.points[nodes][None], axis=2).min(axis=1) \
            if len(nodes) * len(d) < 5_000_000 else cKDTree(self.model.mesh.points[nodes]).query(
            self.model.mesh.points)[0]
        d = np.where(held, 1.0, np.where(self.used & (x < 0.5 * math.pi * self.width), 1.0 - np.sin(np.minimum(
            x / self.width, 0.5 * math.pi)), 0.0))                                    # that of a straight crack
        for _ in range(50):
            _, r, w2 = self.crack_energy(d)
            free = self.used & ~held & ((d > 0.0) | (r < 0.0))
            if not free.any() or float(np.abs(r[free] / self.volume[free]).max()) < 1e-8 * c / self.width:
                break
            on = np.flatnonzero(free)
            H = self.pattern.assemble((c / self.width * w2 * self.dV @ self.NN).reshape(self.GG.shape)
                                      + 2.0 * c * self.width * self.GG)
            step = np.zeros(len(d))
            step[on] = Factorization(H[on][:, on], "symmetric_indefinite").solve(-r[on])
            d = np.clip(d + step, 0.0, 1.0)
        return d

    def _grow(self, d: np.ndarray, mu: float, Y: np.ndarray, low: np.ndarray, U: float, tol: float
              ) -> tuple[np.ndarray, float]:
        """Damage ≥ ``low`` and μ = λ² with the energy ``U`` of the crack, from ``d`` and ``mu``. Newton's method for
        both; a node at its lower bound that the load does not push beyond it stays there."""
        c = self.energy / self.density.c_w
        size = c / self.width * np.maximum(self.volume, 1e-300)
        for _ in range(200):
            now, r0, w2 = self.crack_energy(d)
            g2 = cohesive_degradation(d[self.cells] @ self.N.T, self.a1, _KEEP)[2]
            push = self._push(d, Y)
            r = r0 + mu * push
            free = self.used & ((d > low) | (r < 0.0)) & (d < 1.0)
            if not free.any():                                                             # nothing grows at this load
                ways = self.used & (push < 0.0) & (d < 1.0)
                if not ways.any():
                    raise ModelError("nothing that is left is pulled")
                mu = 1.02 * float((r0[ways] / -push[ways]).min())
                continue
            off = max(float(np.abs(r[free] / size[free]).max()), abs(now - U) / U)
            if off < tol:
                return d, mu
            own = (c / self.width * w2 * self.dV @ self.NN).reshape(self.GG.shape) + 2.0 * c * self.width * self.GG
            H = self.pattern.assemble((mu * g2 * Y * self.dV @ self.NN).reshape(self.GG.shape) + own)
            on = np.flatnonzero(free)
            A = Factorization(H[on][:, on], "symmetric_indefinite")
            x = A.solve(np.column_stack([-r[on], -push[on]]))
            # the energy grows with the load by along dμ + bend dμ²/2; around a crack that was there before it is in
            # balance with itself, and there is no first term
            lack, along = U - now - float(r0[on] @ x[:, 0]), float(r0[on] @ x[:, 1])
            whole = np.zeros(len(d))
            whole[on] = x[:, 1]
            bend = float(np.einsum("en,enm,em->", whole[self.cells], own, whole[self.cells]))
            root = max(along ** 2 + 2.0 * bend * lack, 0.0) ** 0.5
            down = along + math.copysign(root, along if abs(along) > 0.1 * root else 1.0)
            dmu = (2.0 * lack / down if root > 0.0 else lack / along) if down else 0.0
            step = np.zeros(len(d))
            step[on] = x[:, 0] + dmu * x[:, 1]
            t = min(1.0, 0.25 / max(float(np.abs(step).max()), 1e-300))
            d = np.clip(d + t * step, low, 1.0)
            mu = max(mu + t * dmu, 0.2 * mu)
        raise ModelError("the damage did not settle; a smaller step helps")

    # ------------------------------------------------------------------------------------------ the path
    def run(self, case: str | None = None, step: float | None = None, until: float = 0.01, steps: int = 400,
            tolerance: float = 3e-3, turns: int = 1000, keep: int = 40, say: Callable[[str], None] = lambda s: None
            ) -> BrokenPart:
        """The path until the part has only the share ``until`` of its stiffness left. ``step``: energy that the crack
        takes at a time, default half of energy · width · thickness (a crack that gets longer by half its width); the
        first steps are smaller, and one that finds no answer is halved."""
        m = self.model
        names, F = m.loads()
        case = names[0] if case is None and len(names) == 1 else case
        if case not in names:
            raise ModelError(f"no load case {case!r}; there are {', '.join(names)}")
        i = names.index(str(case))
        red = m.reduce([str(case)])
        f, u0 = F[:, i], np.asarray(red.u0).reshape(m.n_total, -1)[:, 0]
        if not (np.any(f) or np.any(u0)):
            raise ModelError(f"no load acts in {case!r}")
        thick = m.thickness if m.dim == 2 else 1.0
        step = float(step or 0.5 * self.energy * self.width * (thick if m.dim == 2 else self.width))
        d = self.start.copy()
        u, work, Y = self._equilibrium(d, f, u0, red)
        loaded = bool(np.any(f))
        if loaded and np.any(u0):
            raise ModelError(f"{case!r} has loads and moved supports; what the part carries needs one of the two")
        begun, whole = self.crack_energy(d)[0], work
        whole_there = Y[d[self.cells].max(axis=1) < 0.01]                               # away from cracks from before
        if not float(whole_there.max(initial=0.0)) > 0.0:
            raise ModelError("nothing in the part is pulled")
        first = self.strength / math.sqrt(2.0 * self.E * float(whole_there.max()))
        mu = first ** 2
        rows = [(first, 1.0, 0.0, 0.5 * mu * work)]
        fields, kept, every = [(d, first * u)], [0], 1
        ended, why = "steps", f"{steps} steps were not enough; a larger step helps"
        U, now, smallest, left, n = 0.0, step / 16.0, step / 256.0, 1.0, 0              # the first steps are small ones
        began = None
        while n < steps:
            low, before = d.copy(), (mu, u, work, Y)
            try:
                turn = 0
                while turn < turns:
                    turn += 1
                    new, mu = self._grow(d, mu, Y, low, begun + U + now, 1e-2 * tolerance)
                    change = float(np.abs(self._soft(new) - self._soft(d)).max())
                    d = new
                    u, work, Y = self._equilibrium(d, f, u0, red)
                    if change < tolerance:
                        break
                else:
                    raise ModelError(f"displacements and damage did not settle in {turns} turns")
            except ModelError as e:
                d, (mu, u, work, Y), now = low, before, 0.5 * now
                if now >= smallest:
                    continue
                # a last thread of material: the next energy could only go into a second crack, at a much larger load
                ended, why = ("broken", "") if left < 0.1 else ("stuck", f"after {n} steps: {e}")
                break
            n, U, now = n + 1, U + now, min(step, 2.0 * now)
            began = m.mesh.points[int(np.argmax(d - low))] if began is None else began
            left = whole / work if loaded else work / whole
            lam = math.sqrt(mu)
            rows.append((lam, left, U, 0.5 * mu * work))
            if n % every == 0:
                fields.append((d, lam * u))
                kept.append(n)
                if len(kept) > 2 * keep:
                    fields, kept, every = fields[::2], kept[::2], 2 * every
            say(f"step {n}: factor {lam:.4g}, stiffness left {100 * left:.3g} %, {turn} turns")
            if left < until:
                ended, why = "broken", ""
                break
        if kept[-1] != len(rows) - 1:
            fields.append((d, math.sqrt(mu) * u))
            kept.append(len(rows) - 1)
        lam, left, crack, stored = np.array(rows).T
        # loads: P = λ, q = λ work; moved supports: P = λ work, q = λ (work: of a factor of 1 at that damage)
        P, q = (lam, 2.0 * stored / lam) if loaded else (2.0 * stored / lam, lam)
        return BrokenPart(m, self.width, lam, left, q, crack, stored, _lost(P, q), kept,
                          np.array([v for v, _ in fields]), np.array([v for _, v in fields]), ended, loaded, why,
                          self.turns, began)


def _lost(P: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Work that did not come back on a path from which unloading goes straight to zero: ∫ P² dC/2 with C = q/P, P a
    power of C between two points of the path. A straight line between them would be far too much at the end, where P
    goes to zero and q to infinity."""
    C = np.log(q / P)
    up, a = np.diff(C), 1.0 + 2.0 * np.diff(np.log(P)) / np.where(np.abs(np.diff(C)) > 1e-14, np.diff(C), np.inf)
    each = np.where(np.abs(a * up) > 1e-9, np.expm1(a * up) / np.where(a != 0.0, a, 1.0), up)
    return np.concatenate([[0.0], np.cumsum(0.5 * P[:-1] * q[:-1] * each)])


def until_it_breaks(mesher: Callable[[Any], Mesh], setup: Callable[[Mesh], ElasticModel], strength: float,
                    energy: float, width: float, first: float | None = None, case: str | None = None,
                    share: float | None = None, max_cells: int = 200_000, growth: float = 0.35,
                    say: Callable[[str], None] = lambda s: None, cracks: Sequence[str] = (), **how: Any) -> BrokenPart:
    """The path of a part whose crack is ``width`` wide in the mesh. It is broken first with a crack of the width
    ``first`` (default four times as wide) and a mesh that is even all over, with cells twice as large as they should be
    because this one only has to find the way; then with half of that width and cells that are small where the crack
    went before, and so on. ``rounds`` of the result has cells, width and largest factor of every one; how much the last
    two differ says how far the answer still depends on the width. ``mesher`` and ``setup`` as for
    :func:`~toporlogy.fem.mesh.recovery.adapt`; ``share``: largest cells in the crack over its width (default
    0.45 with quadratic displacements, 0.25 with linear ones); ``how``: for :meth:`Breaking.run`."""
    if not 0.0 < width <= (first or 4.0 * width):
        raise ModelError("the first width is not smaller than the last one")
    now, wide = float(first or 4.0 * width), None if share is None else float(share)
    ask: Any = (0.3 if wide is None else 0.7 * wide) * now * (1.0 if now <= width * (1.0 + 1e-9) else 2.0)
    coarse = ask
    rounds: list[tuple[int, float, float]] = []
    out: BrokenPart | None = None
    while True:
        mesh = mesher(ask)
        wide = wide if wide is not None else 0.45 if mesh.ref.degree > 1 else 0.25
        if mesh.n_cells > max_cells:
            if out is None:
                raise ModelError(f"{mesh.n_cells} cells for a crack {now:.3g} wide, more than {max_cells}")
            out.notes.append(f"stopped at a width of {out.width:.3g}: half of it needs {mesh.n_cells} cells")
            return out
        out = Breaking(setup(mesh), strength, energy, now, cracks).run(case, **how)
        rounds.append((mesh.n_cells, now, float(out.load.max())))
        out.rounds = list(rounds)
        say(f"{mesh.n_cells} cells, crack {now:.3g} wide: the part carries {out.load.max():.5g} times the load")
        if now <= width * (1.0 + 1e-9):
            return out
        near = np.flatnonzero(out.damage[-1][mesh.cells].max(axis=1) > 0.02)
        now = max(0.5 * now, float(width))
        ask = SizeField(coarse, growth, mesh.cell_centroids()[near], np.full(len(near), 0.7 * wide * now))
