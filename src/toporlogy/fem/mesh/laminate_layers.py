"""Plies that crack and layers that come loose from each other, in one calculation in the plane of the laminate.

:mod:`toporlogy.fem.mesh.laminate_damage` gives all plies of a point the same strain, so a broken ply can only be
relieved by its neighbours breaking too. Here the laminate is a stack of membranes (:class:`PlyLayer`), each with its
own displacements and with the damage of its plies (:class:`~toporlogy.core.ply_damage.LaminateDamage`), and between two
of them there is a face that carries shear and can come loose (:class:`SlidingFaces`):

    div N_k + τ_{k,k+1} − τ_{k−1,k} = 0 ,    τ = τ(δ) ,   δ = u_{k+1} − u_k .

τ(δ) is the cohesive law of :mod:`toporlogy.core.cohesive` in pure shear: linear with the stiffness K up to the strength
S, then softening, G_IIc in all (G_IIIc is the same there).

**Stiffness of a face.** A layer has one displacement through its thickness, but it is sheared: with τ on one face and
nothing on the other the shear stress falls linearly through the thickness t, and the mean displacement lies τ t/(3 G)
behind that of the face. Two such layers give :func:`face_stiffness`,

    K = 1/(t₁/(3 G₁) + t₂/(3 G₂)) ,

with the shear moduli out of the plane. This is a shear lag, not elasticity: how the stress comes back beside a crack is
right to some per cent of what the crack costs in stiffness (compared with sections of finite elements). The load at
which a long face comes loose does not depend on K or S, only on G_IIc and the stiffness of the layers. Thick layers are
so soft in shear that they hold more energy at the strength, S²/(2K), than the face can take, and no law with these
three numbers exists; :func:`face_law` lowers the strength then, which moves the onset and not the force.

**What a crack in a ply does then** (A = E t of the layers, per width; 1 goes on, 2 is cracked). The crack stops at the
face; the cracked layer takes its load back over some lengths 1/ω, ω² = K(1/A₁ + 1/A₂), so the next crack needs room.
When the force per width reaches

    P = √(2 G_IIc A₁(A₁ + A₂)/A₂) ,

the face comes loose from the crack on, at this constant load. Thin layers crack first and come loose later, thick ones
come loose with their first crack.

**Limits.** The layers stay flat and in contact: only shear between them (modes II and III), no opening, no peel at a
free edge, no bending, no sublaminate that buckles. A layer has no other damage across its thickness than that of its
plies. A quarter or half model needs layers that are symmetric themselves: 0°, 90° or as much +θ as −θ in one layer.

Faces with a ``viscosity`` follow their law with the delay of the ply damage, for the events without equilibrium of
:meth:`~toporlogy.fem.mesh.history.HistoryProblem.follow`. Checks: ``docs/foundations/prereg/FD_L03_layers.md``.
"""
from __future__ import annotations

import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.ply_damage import LaminateDamage, PlyElasticity, PlyToughness
from toporlogy.core.regions import MaterialRegions
from toporlogy.core.validity import ValidityWarning
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import Pattern, assemble_vector
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.laminate_damage import band_widths
from toporlogy.fem.mesh.mesh import Mesh

__all__ = ["LayeredLaminate", "LayeredPath", "PlyLayer", "SlidingFaces", "face_law", "face_stiffness",
           "loosening_force"]


def face_stiffness(t1: float, G1: float, t2: float, G2: float) -> float:
    """K = 1/(t₁/(3 G₁) + t₂/(3 G₂)) of the module notes; ``G``: shear modulus out of the plane in the direction in
    which the layers slide (G₁₃ along the fibres, G₂₃ across them). A layer cut by a plane of symmetry counts with its
    half."""
    if min(t1, t2, G1, G2) <= 0.0:
        raise ValueError("face_stiffness: thicknesses and shear moduli > 0 are required")
    return 3.0 / (t1 / G1 + t2 / G2)


def face_law(strength: float, toughness: float, t1: float, G1: float, t2: float, G2: float) -> CohesiveLaw:
    """The cohesive law of a face with the shear ``strength`` S and the ``toughness`` G_IIc between two layers
    (:func:`face_stiffness`). S is lowered to √(0.8 · 2 G_IIc K) where it is higher, with a warning (module notes)."""
    K = face_stiffness(t1, G1, t2, G2)
    most = float(np.sqrt(0.8 * 2.0 * toughness * K))
    if strength > most:
        warnings.warn(f"the layers hold more energy in shear at {strength:.4g} than their face can take: its strength "
                      f"is set to {most:.4g}; the force at which it comes loose stays", ValidityWarning, stacklevel=2)
    s = min(float(strength), most)
    return CohesiveLaw(K, s, s, toughness, toughness, 1.0)


def loosening_force(toughness: float, whole: float, cracked: float) -> float:
    """√(2 G A₁(A₁ + A₂)/A₂): the force per width at which a face comes loose from a crack through the layer of the
    stiffness A₂ = ``cracked`` beside a layer of A₁ = ``whole`` (force per width and strain)."""
    if min(toughness, whole, cracked) <= 0.0:
        raise ValueError("loosening_force: toughness and stiffnesses > 0 are required")
    return float(np.sqrt(2.0 * toughness * whole * (whole + cracked) / cracked))


def _along(law: CohesiveLaw, damage: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(½ K λ², ∫ ½ K λ² dd) at the separation λ at which ``law`` has this damage in shear."""
    first, last = law.S / law.K, 2.0 * law.GIIc / law.S
    at = first * last / (last - damage * (last - first))
    return 0.5 * law.K * at ** 2, 0.5 * law.K * first * last * (at - first) / (last - first)


class SlidingFaces:
    """The faces between ``layers`` copies of ``mesh`` whose nodes are numbered layer by layer, with one cohesive law
    per face; for ``HistoryProblem.between``. The state is kept here: ``damage`` and ``spent`` (energy per area) of
    every point of every face, with the integration points of the cells."""

    def __init__(self, mesh: Mesh, layers: int, laws: Sequence[CohesiveLaw], viscosity: float = 0.0) -> None:
        if mesh.dim != 2 or layers < 2 or len(laws) != layers - 1:
            raise ValueError(f"SlidingFaces: a plane mesh, at least two layers and one law per face are required, got "
                             f"{layers} layers and {len(laws)} laws")
        if any(law.T != law.S or not law.symmetric_tangent for law in laws):
            raise ValueError("SlidingFaces: laws with the same strength in both directions of the face and "
                             "history='frozen'")
        if not viscosity >= 0.0:
            raise ValueError("SlidingFaces: viscosity >= 0 is required")
        self.laws, self.viscosity = list(laws), float(viscosity)
        g = kn.geometry(mesh.ref, mesh.cell_points(), kn.cell_rule(mesh.ref, mesh.cell_points()))
        self.dA, nn = g.dV, mesh.ref.n_nodes                                                     # (ne, nq)
        self.B = np.zeros((g.N.shape[0], 2, 4 * nn))                                             # δ = B u of one cell
        for c in range(2):
            self.B[:, c, c:2 * nn:2] = -g.N
            self.B[:, c, 2 * nn + c::2] = g.N
        own, step = mesh.cell_dofs(2), 2 * mesh.n_nodes
        self.dofs = [np.concatenate([own + i * step, own + (i + 1) * step], axis=1) for i in range(layers - 1)]
        self.ndof = layers * step
        self.pattern = Pattern(np.vstack(self.dofs), (self.ndof, self.ndof))
        self.reset()

    def reset(self) -> None:
        """Whole faces."""
        n = self.dA.size
        self.committed: list[dict[str, np.ndarray]] = [{**law.initial_state(n), "spent": np.zeros(n)}
                                                       for law in self.laws]

    def loosen(self, face: int, points: np.ndarray) -> None:
        """Points (cells, points of a cell) of ``face`` that never were bonded; no energy counts for them."""
        law, old, at = self.laws[face], self.committed[face], np.asarray(points, bool).reshape(-1)
        first = law.S / law.K
        for name, value in (("damage", 1.0 - law.k), ("lambda0", first), ("mode_mix0", 1.0),
                            ("lambdaf", 2.0 * law.GIIc / law.S), ("kappa", 2.0 * law.GIIc / law.S)):
            old[name] = np.where(at, value, old[name])

    def slip(self, u: np.ndarray, face: int) -> np.ndarray:
        """(cells, points, 2) of u of the upper layer minus that of the lower."""
        return np.asarray(np.einsum("qcj,ej->eqc", self.B, np.asarray(u, float)[self.dofs[face]]))

    def forces(self, u: np.ndarray, dt: float = 1.0) -> tuple[np.ndarray, sp.csr_matrix, list[dict[str, np.ndarray]]]:
        """(nodal forces, their derivative, new state) at the displacements ``u`` of all layers."""
        beta = 1.0 if self.viscosity == 0.0 else dt / (dt + self.viscosity)
        fe, Ke, state = [], [], []
        for i, (law, old) in enumerate(zip(self.laws, self.committed, strict=True)):
            d = self.slip(u, i).reshape(-1, 2)
            r = law.update(np.column_stack([np.zeros(len(d)), d]), old)
            assert r.tangent is not None
            goal = r.trial_state["damage"]
            now = old["damage"] + beta * (goal - old["damage"])
            C = beta * r.tangent[:, 1:, 1:]
            C[:, [0, 1], [0, 1]] += (law.K * (1.0 - now - beta * (1.0 - goal)))[:, None]
            # exact along the law; what a face takes on top while it lags behind (viscosity) is an estimate
            (here, spent), was, more = _along(law, now), _along(law, old["damage"])[1], _along(law, goal)[0]
            state.append({**r.trial_state, "damage": now,
                          "spent": old["spent"] + spent - was + (more - here) * (now - old["damage"])})
            w, t = self.dA, (law.K * (1.0 - now))[:, None] * d
            fe.append(np.einsum("eqc,qcj,eq->ej", t.reshape(*w.shape, 2), self.B, w))
            Ke.append(np.einsum("qcj,eqcd,qdl,eq->ejl", self.B, C.reshape(*w.shape, 2, 2), self.B, w, optimize=True))
        f = assemble_vector(self.ndof, np.vstack(self.dofs), np.vstack(fe))
        return f, self.pattern.assemble(np.concatenate(Ke)).tocsr(), state

    def keep(self, state: list[dict[str, np.ndarray]]) -> None:
        self.committed = state

    def grown(self, state: list[dict[str, np.ndarray]]) -> float:
        """The largest growth of the damage of a point from the present state to ``state``."""
        return max(float(np.max(new["damage"] - old["damage"])) for new, old in zip(state, self.committed, strict=True))

    def spent(self) -> np.ndarray:
        """Energy that has gone into each face."""
        return np.array([float(np.sum(s["spent"] * self.dA.reshape(-1))) for s in self.committed])

    def loose(self, above: float = 0.99) -> np.ndarray:
        """Area of each face whose damage is ``above`` this."""
        return np.array([float(self.dA.reshape(-1)[s["damage"] > above].sum()) for s in self.committed])


@dataclass(frozen=True)
class PlyLayer:
    """Plies that stay together: ``plies`` = [(angle in degrees from x, share of the thickness), ...], ``thickness`` of
    the layer, ``strength`` one or one per ply, ``spacing`` the smallest distance of its matrix cracks (None: the size
    of the cells), ``quality`` a factor on the strengths, one or one per integration point."""

    plies: Sequence[tuple[float, float]]
    thickness: float
    strength: OrthotropicStrength | Sequence[OrthotropicStrength]
    spacing: float | None = None
    quality: Any = 1.0

    def __post_init__(self) -> None:
        if not self.plies or not self.thickness > 0.0:
            raise ValueError("PlyLayer: at least one ply and a thickness > 0 are required")


@dataclass
class LayeredPath:
    """``factor`` of the load and the controlled displacement at every point (from the start on), energy ``cracks``
    (points, layers, 5) by :data:`~toporlogy.core.ply_damage.DAMAGE_MODES`, energy ``faces`` and area ``loose`` (points,
    faces) of what has come loose, ``moved`` the displacement along the load, Σ qᵀu; ``jumps`` as in
    :class:`~toporlogy.fem.mesh.history.FollowedPath`, ``watched`` the answers of ``watch``."""

    ok: bool
    reason: str
    jumps: list[int]
    factor: np.ndarray
    control: np.ndarray
    cracks: np.ndarray
    faces: np.ndarray
    loose: np.ndarray
    moved: np.ndarray
    watched: list[Any] = field(default_factory=list)

    def work(self) -> np.ndarray:
        """Work of the load along the path (trapezoidal rule)."""
        return np.concatenate([[0.0], np.cumsum(0.5 * (self.factor[1:] + self.factor[:-1]) * np.diff(self.moved))])


class LayeredLaminate:
    """``layers`` of a laminate on the plane ``mesh`` with a cohesive law for every face between two of them (module
    notes). ``normal``, ``mirror``: the row of a crack band for :func:`~toporlogy.fem.mesh.laminate_damage.band_widths`,
    the same for all layers; further options go to :class:`~toporlogy.core.ply_damage.LaminateDamage`. Displacements of
    layer k at the nodes n are the unknowns ``dofs(k, n, axis)`` of ``problem``."""

    def __init__(self, mesh: Mesh, layers: Sequence[PlyLayer], elastic: PlyElasticity, toughness: PlyToughness,
                 laws: Sequence[CohesiveLaw], normal: Any = None, mirror: Any = None, viscosity: float = 1e-3,
                 solver: str = "auto", **options: Any) -> None:
        m, n = len(layers), mesh.n_nodes
        self.mesh, self.layers = mesh, list(layers)
        self.faces = SlidingFaces(mesh, m, laws, viscosity)
        nq, most = self.faces.dA.shape[1], max(len(g.plies) for g in layers)
        self.laws = []
        for g in self.layers:
            # every law needs the same number of plies: the first ply is cut into equal parts
            more = most - len(g.plies)
            (a, f), rest = g.plies[0], list(g.plies[1:])
            plies = [(a, f / (more + 1))] * (more + 1) + rest
            s = [g.strength] * len(g.plies) if isinstance(g.strength, OrthotropicStrength) else list(g.strength)
            strength = [s[0]] * more + s
            w = band_widths(mesh, [b for b, _ in plies], normal, mirror, nq)
            self.laws.append(LaminateDamage(elastic, strength, toughness, plies, w, spacing=g.spacing,
                                            quality=g.quality, viscosity=viscosity, **options))
        stack = Mesh(np.tile(mesh.points, (m, 1)), np.vstack([mesh.cells + k * n for k in range(m)]), mesh.element)
        model = MaterialRegions.of_cells(self.laws, np.repeat(np.arange(m), mesh.n_cells), nq)
        self.problem = HistoryProblem(stack, model, 1.0, "stress", solver=solver, on_outside="ignore")
        self.problem.restart(np.repeat([g.thickness for g in self.layers], mesh.n_cells))
        self.problem.between = self.faces
        # stiffness (layers, 3, 3) per width of the whole layers
        self.A = np.array([_at_rest(law) * g.thickness for law, g in zip(self.laws, self.layers, strict=True)])

    def dofs(self, layer: int, nodes: Any, axis: int) -> np.ndarray:
        """Unknowns of the displacement along ``axis`` (0, 1) of ``nodes`` of the mesh in ``layer``."""
        return 2 * (layer * self.mesh.n_nodes + np.asarray(nodes, np.int64).reshape(-1)) + axis

    def pull(self, nodes: Any, axis: int, sideways: str = "free") -> np.ndarray:
        """Nodal forces of a mean force 1 per width along ``axis`` at the straight edge with ``nodes``, shared among the
        layers so that whole ones would all strain alike; ``sideways``: whether they may contract across, free or
        held."""
        if sideways not in ("free", "held"):
            raise ValueError(f"sideways: free | held, got {sideways!r}")
        nodes = np.asarray(nodes, np.int64).reshape(-1)
        s = self.mesh.points[nodes, 1 - axis]
        order = np.argsort(s)
        nodes, d = nodes[order], np.diff(s[order])
        width = np.zeros(len(nodes))
        width[:-1] += 0.5 * d
        width[1:] += 0.5 * d
        whole = self.A.sum(axis=0)
        e = np.linalg.solve(whole, np.eye(3)[axis]) if sideways == "free" else np.eye(3)[axis] / whole[axis, axis]
        out = np.zeros(self.problem.ndof)
        for k, A in enumerate(self.A):
            out[self.dofs(k, nodes, axis)] = float(A[axis] @ e) * width
        return out

    def follow(self, load: np.ndarray, control: Any, targets: Sequence[float], held: Any,
               watch: Callable[[np.ndarray, float], Any] | None = None, **options: Any) -> LayeredPath:
        """:meth:`~toporlogy.fem.mesh.history.HistoryProblem.follow` with the energies of cracks and faces at every
        point; ``watch(u, λ)`` adds its own answers. The first point of the result is the state before."""
        dV = self.problem.dV * self.problem.scale[:, None]
        dV = dV.reshape(len(self.layers), -1)
        q = np.asarray(load, float)

        def cracks(spent: np.ndarray) -> np.ndarray:
            by = spent.reshape(len(self.layers), -1, *spent.shape[1:])
            return np.array([np.einsum("n,p,npa->a", dV[k], law.share, by[k]) for k, law in enumerate(self.laws)])
        first = (cracks(self.problem.store.committed["dissipated"]), self.faces.spent(), self.faces.loose(),
                 float(q @ self.problem.u), None if watch is None else watch(self.problem.u, 0.0))

        def seen(u: np.ndarray, lam: float, r: Any) -> tuple[Any, ...]:
            return (cracks(r.trial_state["dissipated"]), self.faces.spent(), self.faces.loose(), float(q @ u),
                    None if watch is None else watch(u, lam))
        p = self.problem.follow(q, control, targets, held, watch=seen, **options)
        rows = [first, *p.watched][-len(p.factor):] if len(p.factor) else [first]
        return LayeredPath(p.ok, p.reason, p.jumps, p.factor, p.control, np.array([r[0] for r in rows]),
                           np.array([r[1] for r in rows]), np.array([r[2] for r in rows]),
                           np.array([r[3] for r in rows]), [r[4] for r in rows])


def _at_rest(law: LaminateDamage) -> np.ndarray:
    """The stiffness (3, 3) of the plies of ``law`` before anything is broken."""
    n = law.band.shape[0]
    r = law.evaluate(Kinematics(np.zeros((n, 2, 2)), "small", "stress"), None, law.initial_state(n),
                     MaterialRequest(step=TimeStep(0.0, 1.0)))
    assert r.tangent is not None
    return np.asarray(r.tangent[0])
