"""Exact gradients of a history on a general mesh, for every law with a derivative of its update (WP15-T1).

:class:`SolvedHistory` runs a :class:`~toporlogy.fem.mesh.history.HistoryProblem` along a path of loads and prescribed
displacements and differentiates any scalar J of what came out: displacements of all steps, reactions, state and
stress of any step. It returns dJ with respect to

* ``scale``, the factor of every cell (the coupling to a design density);
* the ``parameters`` of the law (for a fit to a test);
* the ``loads`` and the ``prescribed`` displacements of every step, and the initial state.

The step n solves f_int(u_n, z_(n-1)) = f_n on the free unknowns, with z_n = Z(eps(u_n), z_(n-1)). With the adjoint
state zb_N = dJ/dz_N the reverse pass goes n = N … 1 (S, Z: stress and new state of the law; w: factor times volume):

    K_n^T lam_n = -(dJ/du_n + B^T [S_eps^T sb_n + Z_eps^T zb_n])       on the free unknowns,
    lam_n       = dJ/dR_n        where the displacement is prescribed (R: reaction),
    zb_(n-1)    = dJ/dz_(n-1) + Z_z^T zb_n + S_z^T (sb_n + w B lam_n) ,    sb_n = dJ/dsigma_n ,
    dJ/dscale  += lam_n . f_int(sigma_n)   per cell ,      dJ/dtheta += Z_theta^T zb_n + S_theta^T (sb_n + w B lam_n) .

One factorisation per step, solved with the transposed matrix, whatever the number of responses. It is the derivative
of the discrete equations, step sizes included, and not an approximation of one; its error is that of the equilibrium
iterations (``tol``).

**Memory.** Displacements of all steps are kept. States are kept at every ``every``-th step only; in between they are
found again by running the law along the known displacements, without any equilibrium iteration, and are equal to the
last bit. ``every=None`` keeps all states up to :data:`KEEP` bytes and every √N-th above it.

**Where the derivative has two sides.** A quadrature point on the yield surface has two one-sided derivatives; the side
the calculation took is used. ``near_switch`` counts the points that were within 1e-6 of the yield stress of the other
side in some step. A jump of the path (snap-through, a peak load passed under load control) is not differentiable at
all and is not recognised here.

Small-strain laws only. A law that offers no derivative is refused before anything is solved.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import torch

from toporlogy.core.constitutive import Kinematics, MaterialRequest, TimeStep
from toporlogy.core.update_derivative import (DerivativeUnavailable, StateVector, derivative_method,
                                              derivative_parameters, update_derivative)
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.assembly import assemble_vector
from toporlogy.fem.mesh.history import HistoryProblem

__all__ = ["KEEP", "HistoryGradient", "HistoryResponses", "HistoryStep", "HistoryView", "SolvedHistory",
           "end_compliance", "external_work", "point_pnorm"]

KEEP = 512 * 1024 ** 2                       # bytes of states kept without checkpoints
_NEAR = 1e-6                                 # of the yield stress


@dataclass(frozen=True)
class HistoryStep:
    """One step of a path: its time step, the nodal forces at its end, the prescribed displacements (dofs, values)."""

    step: TimeStep
    f_ext: np.ndarray | None = None
    prescribed: tuple[Any, Any] | None = None


class HistoryView:
    """What a response may depend on, as tensors that remember what was used. Steps count from 0; -1 is the last."""

    def __init__(self, run: SolvedHistory) -> None:
        self._run = run
        self.u = torch.tensor(np.array(run.u), requires_grad=True)                                 # (N, ndof)
        self.scale = torch.tensor(run.scale, requires_grad=True)                                   # (ne,)
        self.loads = torch.tensor(np.array(run.f), requires_grad=True)                             # (N, ndof)
        self.volume = torch.tensor(run.problem.dV)                                                 # (ne, nq)
        self.times = np.array([s.step.t_next for s in run.path])
        self._reactions: dict[int, torch.Tensor] = {}
        self._stress: dict[int, torch.Tensor] = {}
        self._state: dict[tuple[str, int], torch.Tensor] = {}

    def _step(self, n: int) -> int:
        N = len(self._run.path)
        if not -N <= n < N:
            raise IndexError(f"step {n} of a path with {N} steps")
        return n % N

    def reactions(self, n: int = -1) -> torch.Tensor:
        """Forces of the supports at the prescribed displacements of step n, in their order."""
        n = self._step(n)
        if n not in self._reactions:
            self._reactions[n] = torch.tensor(self._run.reactions[n], requires_grad=True)
        return self._reactions[n]

    def stress(self, n: int = -1) -> torch.Tensor:
        """Stress of the law at the end of step n (ne, nq, k), without the factor of the cell."""
        n = self._step(n)
        if n not in self._stress:
            self._stress[n] = torch.tensor(self._run._respond(n).stress.reshape(self._run._shape), requires_grad=True)
        return self._stress[n]

    def state(self, name: str, n: int = -1) -> torch.Tensor:
        """State field at the end of step n (ne, nq, …)."""
        n = self._step(n)
        if (name, n) not in self._state:
            v = self._run._after(n)[name]
            self._state[name, n] = torch.tensor(v.reshape(*self._run._shape[:2], *v.shape[1:]), requires_grad=True)
        return self._state[name, n]


@dataclass
class HistoryGradient:
    """Derivatives of one response (module notes): ``loads[n]`` by the nodal forces of step n, ``prescribed[n]`` by the
    values of its prescribed displacements."""

    scale: np.ndarray
    parameters: dict[str, float]
    loads: list[np.ndarray] = field(default_factory=list)
    prescribed: list[np.ndarray] = field(default_factory=list)
    initial_state: dict[str, np.ndarray] = field(default_factory=dict)
    near_switch: int = 0


class SolvedHistory:
    """``problem``, restarted with ``scale`` and solved along ``path``; ``options`` go to
    :meth:`~toporlogy.fem.mesh.history.HistoryProblem.step`. ``initial``: state fields at the start that are not zero,
    for example a plastic strain from forming. ``differences=True`` allows laws whose derivative can only be had by
    differences (:mod:`toporlogy.core.update_derivative`). A rejected step raises ``StepRejected``."""

    def __init__(self, problem: HistoryProblem, path: Sequence[HistoryStep], scale: Any = None,
                 every: int | None = None, initial: Mapping[str, np.ndarray] | None = None, differences: bool = False,
                 **options: Any) -> None:
        model = problem.model
        if problem.measure != "small":
            raise DerivativeUnavailable(f"{model.name}: gradients of a history are written for small-strain laws")
        if derivative_method(model) == "differences" and not differences:
            raise DerivativeUnavailable(f"{model.name} offers no exact derivative of its update; differences=True "
                                        "takes it by differences")
        if not path:
            raise ValueError("the path has no step")
        problem.restart(scale)
        if initial:
            unknown = set(initial) - set(problem.store.committed)
            if unknown:
                raise ValueError(f"initial: {model.name} has no state field {', '.join(sorted(unknown))}")
            problem.store.restore({**problem.store.committed, **initial})
        self.problem, self.path, self.differences = problem, list(path), differences
        self.scale, self._dVs = problem.scale, problem._dVs      # a restart makes new ones, so this run keeps its own
        self.vector, n_points = StateVector(model), problem.ne * problem.nq
        self._shape = (problem.ne, problem.nq, problem.k)
        N = len(self.path)
        size = 8 * n_points * max(1, sum(int(np.prod(v.shape[1:])) for v in model.initial_state(1).values()))
        self.every = int(every) if every else 1 if N * size <= KEEP else math.ceil(math.sqrt(N))
        self.u: list[np.ndarray] = []
        self.f: list[np.ndarray] = []
        self.reactions: list[np.ndarray] = []
        self._kept = {0: problem.store.checkpoint()}
        self._segment: tuple[int, list[dict[str, np.ndarray]]] = (-1, [])
        for n, s in enumerate(self.path):
            r = problem.step(s.step, s.f_ext, s.prescribed, **options)
            self.u.append(r.u)
            self.f.append(np.zeros(problem.ndof) if s.f_ext is None else np.asarray(s.f_ext, float).reshape(-1).copy())
            self.reactions.append(r.reactions)
            if (n + 1) % self.every == 0 or n + 1 == N:
                self._kept[n + 1] = problem.store.checkpoint()
        self.cost = problem.cost

    # ---------------------------------------------------------------- states along the known displacements
    def _call(self, n: int, state: dict[str, np.ndarray], tangent: bool) -> tuple[Kinematics, MaterialRequest, Any]:
        p = self.problem
        kin = Kinematics(p._grad(self.u[n]), "small", p.plane)
        request = MaterialRequest(tangent=tangent, step=self.path[n].step)
        return kin, request, p.model.evaluate(kin, None, state, request)

    def _before(self, n: int) -> dict[str, np.ndarray]:
        """State at the start of step n; the states between two kept ones are found once and held together."""
        if n in self._kept:
            return self._kept[n]
        first = n - n % self.every
        if self._segment[0] != first:
            states = [self._kept[first]]
            for m in range(first, min(first + self.every, len(self.path)) - 1):
                states.append(self._call(m, states[-1], False)[2].trial_state or {})
            self._segment = (first, states)
        return self._segment[1][n - first]

    def _after(self, n: int) -> dict[str, np.ndarray]:
        return self._before(n + 1)

    def _respond(self, n: int) -> Any:
        return self._call(n, self._before(n), False)[2]

    # ---------------------------------------------------------------- responses
    def value(self, response: Callable[[HistoryView], torch.Tensor]) -> float:
        return float(response(HistoryView(self)).detach())

    def gradients(self, responses: Sequence[Callable[[HistoryView], torch.Tensor]]
                  ) -> tuple[np.ndarray, list[HistoryGradient]]:
        """Values (m,) of the responses and their derivatives, in one reverse pass."""
        p, N, m = self.problem, len(self.path), len(responses)
        views = [HistoryView(self) for _ in responses]
        with torch.enable_grad():                                       # inside a torch function gradients are off
            values = [r(v) for r, v in zip(responses, views, strict=True)]
            seeds = [_Seeds(v, val, self) for v, val in zip(views, values, strict=True)]
        ones = np.ones((p.ne, p.nq))
        zb = [np.zeros((p.ne * p.nq, self.vector.size)) for _ in range(m)]
        gw = [s.scale for s in seeds]
        names = tuple(derivative_parameters(p.model))
        gt, near = [np.zeros(len(names)) for _ in range(m)], 0
        loads: list[list[np.ndarray]] = [[] for _ in range(m)]
        prescribed: list[list[np.ndarray]] = [[] for _ in range(m)]
        for n in reversed(range(N)):
            old = self._before(n)
            kin, request, r = self._call(n, old, True)
            d = update_derivative(p.model, kin, old, request, r, self.differences)
            if d.margin is not None:
                near += int(np.sum(np.abs(d.margin) <= _NEAR))
            held = self.path[n].prescribed
            pd = np.zeros(0, np.int64) if held is None else np.asarray(held[0], np.int64).reshape(-1)
            free = np.setdiff1d(np.unique(p.cell_dofs), pd)
            sig = r.stress.reshape(self._shape)
            K = self._tangent(r.tangent.reshape(*self._shape, p.k))
            back, lam = [], np.zeros((p.ndof, m))
            for i, s in enumerate(seeds):
                zb[i] = zb[i] + s.state(n)
                e, z0, t = d.vjp(s.stress.get(n), zb[i])
                back.append((e, z0))
                gt[i] += t
                lam[pd, i] = s.reactions.get(n, 0.0)
            rhs = np.stack([s.u[n] + self._collect(e, ones) for s, (e, _) in zip(seeds, back, strict=True)], axis=1)
            rhs += K.T @ lam
            if len(free):
                lam[free] = p.factorize(K, free).solve_transpose(-rhs[free])
            del K
            for i in range(m):
                strain = self._strain(lam[:, i])                                               # B lam (ne, nq, k)
                e2, z2, t = d.vjp((strain * self._dVs[:, :, None]).reshape(-1, p.k), None)
                zb[i] = back[i][1] + z2
                gt[i] += t
                gw[i] = gw[i] + np.einsum("eqk,eqk,eq->e", strain, sig, p.dV)
                loads[i].append(seeds[i].loads[n] - lam[:, i])
                prescribed[i].append((seeds[i].u[n] + self._collect(back[i][0] + e2, ones))[pd])
        out = [HistoryGradient(gw[i], dict(zip(names, map(float, gt[i]), strict=True)), loads[i][::-1],
                               prescribed[i][::-1], self.vector.unpack(zb[i]), near) for i in range(m)]
        return np.array([float(v.detach()) for v in values]), out

    def _tangent(self, C: np.ndarray) -> Any:
        p, nloc = self.problem, self.problem.cell_dofs.shape[1]
        Ke = np.empty((p.ne, nloc, nloc))
        for s in p._cell_blocks():
            Ke[s] = kn.btcb(kn.strain_matrix(p.geom.dNdx[s]), C[s], self._dVs[s])
        return p.pattern.assemble(Ke).tocsr()

    def _strain(self, u: np.ndarray) -> np.ndarray:
        p = self.problem
        out = np.empty(self._shape)
        for s in p._cell_blocks():
            out[s] = np.einsum("eqkj,ej->eqk", kn.strain_matrix(p.geom.dNdx[s]), u[p.cell_dofs[s]])
        return out

    def _collect(self, e: np.ndarray, weight: np.ndarray) -> np.ndarray:
        """Σ_q Bᵀ e as a nodal vector."""
        p, v = self.problem, e.reshape(self._shape)
        fe = np.empty(p.cell_dofs.shape)
        for s in p._cell_blocks():
            fe[s] = kn.bts(kn.strain_matrix(p.geom.dNdx[s]), v[s], weight[s])
        return assemble_vector(p.ndof, p.cell_dofs, fe)


class _Seeds:
    """∂J/∂(everything the response used), sorted by step."""

    def __init__(self, view: HistoryView, value: torch.Tensor, run: SolvedHistory) -> None:
        N, p = len(run.path), run.problem
        leaves: list[tuple[str, Any, torch.Tensor]] = [("u", None, view.u), ("scale", None, view.scale),
                                                       ("loads", None, view.loads)]
        leaves += [("reactions", n, t) for n, t in view._reactions.items()]
        leaves += [("stress", n, t) for n, t in view._stress.items()]
        leaves += [("state", k, t) for k, t in view._state.items()]
        if value.ndim or not value.requires_grad:
            raise ValueError("a response is one number that depends on what the view offers")
        g = torch.autograd.grad(value, [t for _, _, t in leaves], allow_unused=True)
        self.u, self.loads, self.scale = np.zeros((N, p.ndof)), np.zeros((N, p.ndof)), np.zeros(p.ne)
        self.reactions: dict[int, np.ndarray] = {}
        self.stress: dict[int, np.ndarray] = {}
        self._state: dict[int, dict[str, np.ndarray]] = {}
        self._run = run
        for (kind, key, _), x in zip(leaves, g, strict=True):
            if x is None:
                continue
            v = x.detach().numpy()
            if kind in ("u", "scale", "loads"):
                setattr(self, kind, v.copy())
            elif kind == "reactions":
                self.reactions[key] = v
            elif kind == "stress":
                self.stress[key] = v.reshape(-1, p.k)
            else:
                self._state.setdefault(key[1], {})[key[0]] = v.reshape(p.ne * p.nq, *v.shape[2:])

    def state(self, n: int) -> Any:
        return self._run.vector.pack(self._state[n], self._run.problem.ne * self._run.problem.nq) if n in self._state \
            else 0.0


# ---------------------------------------------------------------------------------------------- in a design loop
class _Value(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, scale: torch.Tensor, owner: HistoryResponses) -> torch.Tensor:
        if not ctx.needs_input_grad[0]:
            return torch.tensor(owner.values(scale.detach().numpy()))
        v, G = owner.evaluate(scale.detach().numpy())
        ctx.G = torch.tensor(G)
        return torch.tensor(v)

    @staticmethod
    def backward(ctx: Any, bar: torch.Tensor) -> tuple[torch.Tensor, None]:
        return bar @ ctx.G, None


class HistoryResponses:
    """Responses of a history as a differentiable function of the factors of the cells: ``f(scale)`` (ne,) → (m,). The
    problem is restarted for every call; ``last`` is the last :class:`SolvedHistory`."""

    def __init__(self, problem: HistoryProblem, path: Sequence[HistoryStep],
                 responses: Sequence[Callable[[HistoryView], torch.Tensor]], **options: Any) -> None:
        self.problem, self.path, self.responses, self.options = problem, list(path), list(responses), options
        self.last: SolvedHistory | None = None

    def values(self, scale: np.ndarray) -> np.ndarray:
        """Values (m,) only: no reverse pass."""
        self.last = SolvedHistory(self.problem, self.path, scale, **self.options)
        return np.array([self.last.value(r) for r in self.responses])

    def evaluate(self, scale: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Values (m,) and derivatives (m, ne)."""
        self.last = SolvedHistory(self.problem, self.path, scale, **self.options)
        v, g = self.last.gradients(self.responses)
        return v, np.array([x.scale for x in g])

    def __call__(self, scale: torch.Tensor) -> torch.Tensor:
        out: torch.Tensor = _Value.apply(scale, self)
        return out


# ---------------------------------------------------------------------------------------------- frequent responses
def end_compliance(view: HistoryView) -> torch.Tensor:
    """Load times displacement at the end."""
    return view.loads[-1] @ view.u[-1]


def external_work(view: HistoryView) -> torch.Tensor:
    """Work of loads and supports along the path, by the trapezoidal rule. All steps need the same prescribed dofs."""
    zero = torch.zeros(1, view.u.shape[1], dtype=view.u.dtype)
    u, f = torch.cat([zero, view.u]), torch.cat([zero, view.loads])
    work = 0.5 * ((f[1:] + f[:-1]) * (u[1:] - u[:-1])).sum()
    held = [np.zeros(0, np.int64) if s.prescribed is None else np.asarray(s.prescribed[0], np.int64).reshape(-1)
            for s in view._run.path]
    if any(len(h) for h in held):
        if any(not np.array_equal(h, held[0]) for h in held):
            raise ValueError("external_work: the same prescribed dofs in all steps")
        dofs = torch.as_tensor(held[0])
        R = [torch.zeros(len(dofs), dtype=u.dtype), *(view.reactions(n) for n in range(len(held)))]
        for n in range(len(held)):
            work = work + 0.5 * ((R[n + 1] + R[n]) * (u[n + 1][dofs] - u[n][dofs])).sum()
    return work


def point_pnorm(values: torch.Tensor, view: HistoryView, P: float = 8.0) -> torch.Tensor:
    """(Σ v |x|^P / Σ v)^(1/P) of a field over the points (ne, nq), weighted with their volume: a smooth maximum."""
    v = view.volume / view.volume.sum()
    return ((v * values.abs() ** P).sum()) ** (1.0 / P)
