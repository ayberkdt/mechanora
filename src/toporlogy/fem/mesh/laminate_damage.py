"""Progressive damage of a laminate in its plane on a finite element mesh: crack bands of every ply, and the strength
of a strip with a hole in tension and in compression.

The law is :class:`~toporlogy.core.ply_damage.LaminateDamage`, the solution that of
:class:`~toporlogy.fem.mesh.history.HistoryProblem` with ``plane="stress"``. Bending, delamination and free-edge
stresses are not part of it.

**Width of a crack band** (:func:`band_widths`). The law needs, for each ply and mode, the length ℓ over which one crack
spreads, measured across the crack: along the fibres for a broken fibre, across them for a matrix crack.

* By default ℓ is the extent of the element in that direction.
* Where the crack of the laminate runs along a row of elements, the plies whose cracks are not parallel to it break
  within the same row. With the unit ``normal`` of the row and its height H, a fibre at the angle θ to the normal has
  the length H/|cos θ| inside the row, and that is what its energy is spread over. Beyond 60° the extent of the element
  is taken.
* A row that touches a plane of symmetry has its mirror image on the other side. The crack of the whole part then
  spreads over both, H = 2h. With H = h the model would spend twice the energy (``mirror``).

**A band in a laminate is not only a numerical length.** All plies of an element have the same strain. When the fibres
of one ply break, the opening of its crack stretches the neighbours within the height H of the band, and a low band
lets them reach their own strength while the first ply still carries: the laminate becomes stronger as the mesh becomes
finer. In the part the neighbours are stretched over the length in which the broken ply recovers its stress through
the interfaces. With the shear strength S_L at both faces of a ply of thickness t that is

    H = X_t t/(2 S_L)      (:func:`transfer_length`),

a perfectly plastic shear lag. The band has this height by default, whatever the size of the other elements is. It is an
estimate from ply data, not a measured length; the strength should be given together with its change with H.

**Strip with a hole** (:class:`NotchedLaminate`). A quarter of the strip; a balanced lay-up has the same share of +θ and
−θ, so the mirror image of the one is the other. The load is an even tension at the far end. The path is followed by the
opening of the first element beside the hole, through the largest load. Nothing is taken from tests with a hole, not
even the strength of the laminate without one: that follows from the plies (:func:`laminate_strength`).

Against nine measured strengths of IM7/8552 the errors are −1 to +10 % for holes from 3 to 25 mm. A hole smaller than
twice the height of the band is not resolved: the band averages the stress peak away, +14 % for 2 mm. This case gives a
warning (``docs/foundations/prereg/SD3_ply_damage.md``).

**In compression** (``compression=True``, ``docs/foundations/prereg/FD_L03_compression.md``) the same strip is pressed
together. The fibres fail in kink bands: a ply that has kinked carries a few per cent of its strength on, and the ply
beside it takes its load over the length X_c t/(2 S_L), which is the height of the band here. The strip stays flat;
plies that buckle where they have come loose from their neighbours are not part of it.
"""
from __future__ import annotations

import warnings
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from toporlogy.core.constitutive import Kinematics
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.ply_damage import DAMAGE_MODES, LaminateDamage, PlyElasticity, PlyToughness
from toporlogy.core.regions import MaterialRegions
from toporlogy.core.validity import ValidityWarning
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.open_hole import strip_mesh

__all__ = ["band_widths", "transfer_length", "laminate_strength", "NotchedLaminate", "NotchedResult"]
_STIFF = 1e3                                                                     # the plates that hold a strip


def transfer_length(strength: OrthotropicStrength, ply_thickness: float, compression: bool = False) -> float:
    """X_t t/(2 S_L): the length in which a broken ply between two others recovers its strength (module notes); with X_c
    for a ply that has kinked."""
    a = strength.allowables()
    return a["Xc" if compression else "Xt"] * ply_thickness / (2.0 * a["S12"])


def band_widths(mesh: Mesh, angles: Sequence[float], normal: Any = None, mirror: Any = None,
                points: int = 4) -> np.ndarray:
    """(cells · ``points``, plies, 2) widths ℓ of the module notes for the fibre and the matrix cracks of plies at
    ``angles`` [degrees from x]; ``points``: quadrature points per cell. ``normal``: of the row in which the crack
    runs; ``mirror``: a point of the plane of symmetry with this normal."""
    P = mesh.cell_points()[..., :2]                                                       # (ne, nn, 2)
    th = np.deg2rad(np.asarray(angles, float))
    f = np.stack([np.cos(th), np.sin(th)], -1)
    d = np.stack([f, np.stack([-f[:, 1], f[:, 0]], -1)], 1)                               # (m, 2, 2): fibre, matrix
    out = np.ptp(np.einsum("eni,kai->enka", P, d), axis=1)
    if normal is not None:
        n = np.asarray(normal, float) / np.linalg.norm(normal)
        s = P @ n
        H = np.ptp(s, axis=1)
        if mirror is not None:
            s0 = float(np.asarray(mirror, float) @ n)
            H = np.where((np.abs(s - s0) <= 1e-9 * H[:, None]).sum(axis=1) >= 2, 2.0 * H, H)
        c = np.abs(d @ n)                                                                 # (m, 2)
        out = np.where(c >= 0.5, H[:, None, None] / np.maximum(c, 0.5), out)
    return np.repeat(out, points, axis=0)


def laminate_strength(law: LaminateDamage, direction: float = 0.0, steps: int = 400,
                      largest: float | None = None, compression: bool = False) -> tuple[float, float]:
    """(strength, strain) of the laminate of ``law`` (first point) in uniaxial tension along ``direction`` [degrees
    from x], or in ``compression``: the largest mean stress of a uniform strip whose other two stresses vanish, and its
    strain, both as magnitudes. Such a strip does not buckle."""
    sign = -1.0 if compression else 1.0
    c, s = np.cos(np.deg2rad(direction)), np.sin(np.deg2rad(direction))
    Te = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])
    top = 2.0 * float(law.X["fibre_tension"].max()) / law.elastic.E1 if largest is None else float(largest)
    state: Any = law.initial_state(law.band.shape[0])
    e, best = np.zeros(3), (0.0, 0.0)
    for v in top * np.arange(1, steps + 1) / steps:
        e[0] = sign * v
        for _ in range(40):
            g = np.linalg.solve(Te, e)                                                    # engineering strains in x, y
            H = np.tile(np.array([[g[0], 0.5 * g[2]], [0.5 * g[2], g[1]]]), (law.band.shape[0], 1, 1))
            r = law.evaluate(Kinematics(H, "small", "stress"), None, state)
            assert r.tangent is not None and r.trial_state is not None
            Ti = np.linalg.inv(Te)
            sig, C = Ti.T @ r.stress[0], Ti.T @ r.tangent[0] @ Ti
            if np.abs(sig[1:]).max() <= 1e-10 * max(abs(sig[0]), 1e-30):
                break
            e[1:] -= np.linalg.solve(C[1:, 1:], sig[1:])
        state = r.trial_state
        if sign * sig[0] > best[0]:
            best = (float(sign * sig[0]), float(v))
    return best


@dataclass
class NotchedResult:
    """``strength``: largest remote (gross) stress; the path: ``opening`` of the first element beside the hole, remote
    ``stress``, mean displacement ``end`` of the loaded edge, ``dissipated`` energy by mode (points, 5) of the quarter;
    ``damage`` at the largest load: mode → (cells,) largest loss over the plies; ``crack``: length over which the fibres
    of the ply along the load are broken by half at that moment; ``ok``: the path passed its largest load; ``jumps``:
    points where the damage went on at constant grips (:meth:`~toporlogy.fem.mesh.history.HistoryProblem.follow`)."""

    strength: float
    ok: bool
    reason: str
    jumps: list[int]
    opening: np.ndarray
    stress: np.ndarray
    end: np.ndarray
    dissipated: np.ndarray
    crack: float
    damage: dict[str, np.ndarray] = field(default_factory=dict)


class NotchedLaminate:
    """Strip of the laminate ``layers`` = [(angle to the load in degrees, share), ...] with a central hole.

    ``band``: height H of the crack band across the ligament, both sides together; ``first``: size of the cells along
    the ligament at the hole; ``around``: cells along the quarter of its edge; ``spacing``, ``wide`` and further
    options go to :class:`~toporlogy.core.ply_damage.LaminateDamage`. ``mirrored=False`` gives the row half its energy
    width, for the negative control. ``compression``: the strip is pressed together; stresses, openings and
    displacements of the result are magnitudes then, and ``crack`` counts kinked fibres. The strip stays flat.
    ``grips``: this much of the ``length`` is held between stiff plates at each end, which matters for strips that are
    not much longer than wide; without them the stress at the ends is even."""

    def __init__(self, diameter: float, width: float, length: float, layers: Sequence[tuple[float, float]],
                 elastic: PlyElasticity, strength: OrthotropicStrength | Sequence[OrthotropicStrength],
                 toughness: PlyToughness, band: float, first: float, around: int = 28, growth: float = 1.05,
                 thickness: float = 1.0, mirrored: bool = True, solver: str = "auto", compression: bool = False,
                 grips: float = 0.0, **options: Any) -> None:
        self.sign = -1.0 if compression else 1.0
        balance: dict[float, float] = {}
        for a, f in layers:
            b = (a + 90.0) % 180.0 - 90.0
            if abs(b) not in (0.0, 90.0):
                balance[abs(b)] = balance.get(abs(b), 0.0) + (f if b > 0 else -f)
        if any(abs(v) > 1e-12 for v in balance.values()):
            raise ValueError("a quarter of the strip needs a balanced lay-up: the same share of +θ and −θ")
        self.mesh, self.ligament = strip_mesh(diameter, width, length, first, growth, around, 0.5 * band)
        self.width, self.layers = float(width), list(layers)
        if band > 0.5 * diameter:
            warnings.warn(f"the crack band ({band:.3g}) is higher than half the hole ({diameter:.3g}): it averages the "
                          "stress peak away, and the strength comes out too high", ValidityWarning, stacklevel=2)
        turned = [(90.0 + a, f) for a, f in layers]                                       # the load is along y
        w = band_widths(self.mesh, [a for a, _ in turned], (0.0, 1.0), (0.0, 0.0) if mirrored else None)
        self.law = LaminateDamage(elastic, strength, toughness, turned, w, **{"viscosity": 1e-3, **options})
        model: Any = self.law
        if grips:
            if not 0.0 < 2.0 * grips < length - diameter:
                raise ValueError("grips: a length at each end that leaves the hole free")
            stiff = self.mesh.cell_centroids()[:, 1] > 0.5 * length - grips
            if not stiff.any():
                raise ValueError(f"grips of {grips:g}: shorter than half a cell at the ends of the strip")
            free = np.repeat(~stiff, len(w) // self.mesh.n_cells)
            more = {"viscosity": 1e-3, **options}
            if np.ndim(more.get("quality", 1.0)):
                more["quality"] = np.asarray(more["quality"], float)[free]
            hard = replace(elastic, E1=_STIFF * elastic.E1, E2=_STIFF * elastic.E2, G12=_STIFF * elastic.G12)
            never = 1e3 * _STIFF * float(self.law.X["fibre_tension"].max())
            whole = OrthotropicStrength(never, never, never, never, never, S23=never)
            model = MaterialRegions.of_cells(
                [LaminateDamage(elastic, strength, toughness, turned, w[free], **more),
                 LaminateDamage(hard, whole, PlyToughness(1e30, 1e30, 1e30, 1e30, 1e30), turned, w[~free],
                                viscosity=more["viscosity"], kinking=False, friction=0.0)],
                stiff, len(w) // self.mesh.n_cells)
        self.problem = HistoryProblem(self.mesh, model, thickness, "stress", solver=solver, on_outside="ignore")
        x, tol = self.mesh.points, 1e-9 * width
        self.held = np.concatenate([2 * np.flatnonzero(np.abs(x[:, 0]) <= tol), 2 * self.ligament + 1])
        top = np.flatnonzero(x[:, 1] >= x[:, 1].max() - tol)
        top = top[np.argsort(x[top, 0])]
        self.top, share = top, np.zeros(len(top))
        d = np.diff(x[top, 0])
        share[:-1] += 0.5 * d
        share[1:] += 0.5 * d
        self.unit = np.zeros(self.mesh.n_nodes * 2)                                       # stress 1 at the far end
        self.unit[2 * top + 1] = share * thickness
        self.mean = share / share.sum()
        self.control = 2 * len(self.ligament) + 1                          # u_y of the next node around the hole

    def run(self, openings: Sequence[float], drop: float = 0.9, tol: float = 1e-8, **options: Any) -> NotchedResult:
        """The path through ``openings`` until the stress has fallen below ``drop`` of its largest value."""
        X = float(self.law.X["fibre_tension"].max())
        largest = [0.0]

        def stop(u: np.ndarray, lam: float) -> bool:
            largest[0] = max(largest[0], lam)
            return lam < drop * largest[0]

        def watch(u: np.ndarray, lam: float, r: Any) -> tuple[float, np.ndarray, np.ndarray]:
            s = r.trial_state
            return float(self.sign * self.mean @ u[2 * self.top + 1]), self._spent(s["dissipated"]), s["r"].copy()
        across = np.zeros(len(self.unit))
        across[self.control] = self.sign
        path = self.problem.follow(self.sign * X * self.unit, across, openings, self.held, tol=tol, stop=stop,
                                   watch=watch, **options)
        stress = X * path.factor
        i = int(np.argmax(stress))
        end = np.array([0.0, *(w[0] for w in path.watched)])
        spent = np.array([np.zeros(5), *(w[1] for w in path.watched)])
        damage: dict[str, np.ndarray] = {}
        crack = 0.0
        if i:
            m = self.law._integrities(path.watched[i - 1][2]).reshape(self.mesh.n_cells, -1, self.law.m, 5)
            damage = {k: 1.0 - m[..., a].min(axis=(1, 2)) for a, k in enumerate(DAMAGE_MODES)}
            along = int(np.argmin([abs((a + 90.0) % 180.0 - 90.0) for a, _ in self.layers]))
            row = np.arange(len(self.ligament) - 1)                                       # cells of the first row
            broken = m[row, :, along, 0 if self.sign > 0.0 else 1].min(axis=1) < 0.5
            crack = float(np.diff(self.mesh.points[self.ligament, 0])[broken].sum())
        passed = bool(path.ok and stress[-1] < drop * stress[i])
        return NotchedResult(float(stress[i]), passed, path.reason, path.jumps, path.control, stress, end, spent, crack,
                             damage)

    def _spent(self, dissipated: np.ndarray) -> np.ndarray:
        """Energy (5,) by mode in the model, from the energies per volume (points, plies, 5) of the law."""
        return np.asarray(np.einsum("n,k,nka->a", self.problem.dV.reshape(-1), self.law.share, dissipated))
