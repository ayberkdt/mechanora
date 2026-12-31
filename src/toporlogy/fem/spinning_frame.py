"""A shaft of beams that turns, seen from outside: whirl, critical speeds and the motion under an unbalance
(``docs/foundations/prereg/GP_G17a_spinning_frame.md``).

    b = beam_of(part, steel, members=24)                             # toporlogy.workflow.slender, from a CAD part
    b.frame.spring(0, {"y": 2e4, "z": 2e4}).fix(0, ["x", "rx"])
    s = SpinningFrame(b.frame)
    s.critical_speeds(2).speeds, s.modes(rate, 6)                    # rad per time

The members that lie along the ``axis`` turn about it with the rate Ω; so do ``discs``, bodies with a polar moment of
inertia at a point, whose mass is given with :meth:`Frame.mass_at`. A piece of shaft with the polar moment of mass j per
length whose axis is tilted by θ_y, θ_z needs the moments jΩθ̇_z about y and −jΩθ̇_y about z. With the same motions of
the members as for the mass, ::

    M ü + (C + ΩG) u̇ + K u = Ω² f(t),      G = ∫ Nᵀ g N dx,   g_{yz} = −g_{zy} = j.

Bearings stand still here, so they may be different in any direction: springs of the frame.

**Critical speeds.** An unbalance turns with the shaft. A motion e^{iΩt} at the rate Ω itself solves
K x = Ω²(M − iG)x, a Hermitian eigenproblem; ``forward`` ones run around in the sense of the spin (whirl above zero),
and only they are excited in bearings that are alike in all directions. A motion whose polar moment is larger than its
moment across has no forward critical speed, and the pencil says so with a negative value.

A solid that turns is :class:`~toporlogy.fem.rotating.RotatingStructure`; it knows what the spin does to the stiffness
of discs and blades, which beams leave out."""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.fem.frame import _G, Frame, _t
from toporlogy.fem.mesh.model import ModelError
from toporlogy.solvers.polynomial_eigen import quadratic_modes

__all__ = ["CriticalSpeeds", "SpinningFrame", "SpinningModes"]


@dataclass(frozen=True, eq=False)
class SpinningModes:
    """Motions x e^{λt} at the ``rate``, seen from outside: ``lam`` (k,) with Im λ ≥ 0, ``shapes`` (points, 6, k)
    complex, ``whirl`` (k,): +1 when all points run around in the sense of the spin, −1 against it, 0 along lines."""

    rate: float
    lam: np.ndarray
    shapes: np.ndarray
    whirl: np.ndarray

    @property
    def frequency(self) -> np.ndarray:
        """Cycles per time."""
        return np.asarray(self.lam.imag / (2.0 * math.pi))


@dataclass(frozen=True, eq=False)
class CriticalSpeeds:
    """``speeds`` (k,) in radians per time, ascending, with ``shapes`` (points, 6, k) and their ``whirl``."""

    speeds: np.ndarray
    shapes: np.ndarray
    whirl: np.ndarray


class SpinningFrame:
    """See the module notes. ``discs``: {point: polar moment of inertia (mass × length²)}."""

    def __init__(self, frame: Frame, axis: Sequence[float] | None = None, discs: Mapping[int, float] | None = None,
                 damping: sp.spmatrix | None = None) -> None:
        if frame.plane:
            raise ModelError("a frame in the plane cannot turn about its axis")
        self.frame = frame
        a = frame.X[-1] - frame.X[0] if axis is None else np.asarray(axis, float)
        self.axis = a / np.linalg.norm(a)
        self.red = frame.reduce(["load"])
        self.K, self.M, self.G = (sp.csr_matrix(self.red.reduce_matrix(A)) for A in (
            frame.stiffness(), frame.mass(), self._gyroscopic(discs or {})))
        self.C = sp.csr_matrix(self.K.shape) if damping is None else sp.csr_matrix(self.red.reduce_matrix(damping))

    def _gyroscopic(self, discs: Mapping[int, float]) -> sp.csr_matrix:
        f = self.frame
        along = f.T[:, 0] @ self.axis
        turns = np.abs(along) > 1.0 - 1e-6                                      # members across it do not spin about it
        g = np.zeros((len(f.members), 6, 6))
        g[turns, 4, 5] = f.I[turns, 3, 3] * np.sign(along[turns])                                      # polar moment
        g[turns, 5, 4] = -g[turns, 4, 5]
        local = np.zeros((len(f.members), 12, 12))
        for p, w in zip(*_G[4], strict=True):
            N = f._shape(0.5 * f.L * (1.0 + p))
            local += (0.5 * w * f.L)[:, None, None] * (_t(N) @ g @ N)
        G = f._assembled(0.5 * (local - _t(local)))
        x, y, z = self.axis
        cross = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
        rows, cols, values = [], [], []
        for node, j in discs.items():
            at = 6 * int(node) + np.arange(3, 6)
            r, c = np.meshgrid(at, at, indexing="ij")
            rows.append(r.ravel())
            cols.append(c.ravel())
            values.append(-float(j) * cross.ravel())                               # H = jΩ e(t), and ė = θ̇ × e
        if rows:
            G = G + sp.csr_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))), shape=G.shape)
        return sp.csr_matrix(G)

    def _shapes(self, X: np.ndarray) -> np.ndarray:
        return np.asarray(self.red.T @ X)[:6 * len(self.frame.X)].reshape(len(self.frame.X), 6, -1)

    def whirl(self, shapes: np.ndarray) -> np.ndarray:
        """2 Im Σ ū_a u_b/Σ(|u_a|² + |u_b|²) over the points, a, b across the axis with a × b along it, for e^{+iωt};
        a motion that runs around in the sense of the spin has u_b behind u_a by a quarter: +1. 0 for a motion along the
        axis or about it, which moves nothing across."""
        e = np.eye(3)[int(np.argmin(np.abs(self.axis)))]
        a = np.cross(self.axis, e)
        a /= np.linalg.norm(a)
        b = np.cross(self.axis, a)
        ua, ub = (np.einsum("nik,i->nk", shapes[:, :3], v) for v in (a, b))
        size = (np.abs(ua) ** 2 + np.abs(ub) ** 2).sum(axis=0)
        far = float(np.linalg.norm(np.ptp(self.frame.X, axis=0)))
        whole = (np.abs(shapes[:, :3]) ** 2 + far ** 2 * np.abs(shapes[:, 3:]) ** 2).sum(axis=(0, 1))
        turned = -2.0 * (ua.conj() * ub).imag.sum(axis=0) / np.maximum(size, 1e-300)
        return np.asarray(np.where(size > 1e-16 * whole, turned, 0.0))

    def modes(self, rate: float, k: int = 6) -> SpinningModes:
        """The ``k`` motions with the smallest frequency at the rate Ω."""
        q = quadratic_modes(self.M, self.C + float(rate) * self.G, self.K, left=False)
        ok = np.flatnonzero(np.isfinite(q.lam) & (q.lam.imag > 1e-9 * np.abs(q.lam)))
        ok = ok[np.argsort(np.abs(q.lam[ok]))][:int(k)]
        s = self._shapes(q.X[:, ok])
        return SpinningModes(float(rate), q.lam[ok], s, self.whirl(s))

    def critical_speeds(self, k: int = 3, forward: bool = True) -> CriticalSpeeds:
        """The ``k`` lowest rates that are frequencies of their own (module notes), undamped."""
        K, B = self.K.toarray(), self.M.toarray() - 1j * self.G.toarray()
        mu, X = sla.eigh(0.5 * (B + B.conj().T), K.astype(complex))                              # B x = K x / Ω²
        on = np.flatnonzero(mu > 1e-14 * np.abs(mu).max())
        on = on[np.argsort(-mu[on])]
        s = self._shapes(X[:, on])
        w = self.whirl(s)
        pick = np.flatnonzero(w > 1e-6)[:k] if forward else np.arange(min(k, len(on)))
        return CriticalSpeeds(1.0 / np.sqrt(mu[on[pick]]), s[..., pick], w[pick])

    def unbalance(self, rate: float, node: int, moment: float) -> np.ndarray:
        """(points, 6) complex motions u, with u e^{iΩt} the steady motion, under a mass × distance ``moment`` at a
        point that turns with the shaft."""
        e = np.eye(3)[int(np.argmin(np.abs(self.axis)))]
        a = np.cross(self.axis, e)
        a /= np.linalg.norm(a)
        f = np.zeros(self.frame.n, complex)
        f[6 * int(node):6 * int(node) + 3] = float(moment) * float(rate) ** 2 * (a - 1j * np.cross(self.axis, a))
        A = self.K - rate ** 2 * self.M + 1j * rate * (self.C + rate * self.G)
        x = np.linalg.solve(A.toarray(), np.asarray(self.red.T.T @ f).ravel())
        return np.asarray(self._shapes(x[:, None])[..., 0])
