"""Conformance of a material law with the constitutive contract and with mechanics
(``docs/foundations/prereg/SB1_conformance.md``).

:func:`check_law` drives a law (any object with the interface of
:class:`~toporlogy.core.constitutive.ConstitutiveModel`) along a closed, non-proportional strain path and measures what
has to hold for a law of its kind. Not every property has to hold for every law, so a :class:`LawCase` states what is
claimed: an elastic domain, isotropy or a group of rotations, a symmetric tangent, state fields that only count. A check
that does not apply says so and gives the reason; it does not count as passed.

==================  ================================================================================================
check               what is measured
==================  ================================================================================================
zero                no strain, one time step: stress and change of the state
initial tangent     smallest over largest eigenvalue (Mandel form) of the tangent of the unloaded law
objectivity         finite strain: S along the path with a random rotation put on every step, F → Q F
symmetry            the stress turns with the loading, for random rotations (isotropic) or those of the claimed group
direction           a law claimed to be anisotropic does react to a general rotation
stress from energy  laws with an energy and no memory: S : dE against differences of the energy
tangent             algorithmic tangent against central differences at four points of the path
tangent symmetric   largest skew part of these tangents
energy balance      work − stored energy − dissipation over the closed path, with N and 4 N steps
dissipation         smallest increment
convergence         stress at three quarters of the path with N, 2 N and 4 N steps
elastic domain      a small closed path: the state is untouched and the stress returns to zero
unload and reload   after flow: a small step back and forth returns to the same stress and state
rollback            the committed state is not touched by an evaluation, and a wild trial leaves no trace
repeatable          the same call twice gives the same bits
points              many points at once give what they give one by one
parameters          parameter sets that make no sense are refused
==================  ================================================================================================

A law in plane stress (attribute ``plane_stress``) goes along the part of the path that lies in its plane.

The limits are those of the arithmetic (1e-10 to 1e-13) where the property is exact, and of the discretisation where it
is one of a time step: the balance has to fall when the steps get smaller. A pass says that the law is implemented as a
consistent law of its kind. It says nothing about a material.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import ConstitutiveFailure, Kinematics, MaterialRequest, TimeStep

__all__ = ["CHECKS", "LawCase", "LawFinding", "check_law", "failed_checks", "strain_path"]

_A = np.array([[0.7, 0.35, -0.2], [0.35, -0.4, 0.25], [-0.2, 0.25, 0.1]])
_B = np.array([[-0.2, 0.5, 0.3], [0.5, 0.6, -0.1], [0.3, -0.1, -0.3]])
_A, _B = _A / np.linalg.norm(_A), _B / np.linalg.norm(_B)
_CORNERS = (np.zeros((3, 3)), _A, 0.6 * _A + 0.8 * _B, -0.5 * _A + 0.5 * _B, np.zeros((3, 3)))


def strain_path(s: float) -> np.ndarray:
    """Closed path of unit size, s in [0, 1]: out along one tensor, across to another, through zero and back."""
    x = min(max(float(s), 0.0), 1.0) * (len(_CORNERS) - 1)
    i = min(int(x), len(_CORNERS) - 2)
    return np.asarray(_CORNERS[i] + (x - i) * (_CORNERS[i + 1] - _CORNERS[i]))


@dataclass(frozen=True)
class LawCase:
    """A law and what is claimed of it.

    ``amplitude``: strain size of the path (small strain, or logarithmic strain ε of F = exp ε); ``duration``: time
    for the path in seconds (0: the law does not know time); ``temperature``: kelvin, constant along the path;
    ``elastic``: strain size within which the response is elastic (None: no such domain); ``reloads``: a small step
    back after flow is elastic; ``symmetry``: None for an isotropic law, else rotations that leave the law unchanged;
    ``symmetric_tangent``; ``counters``: state fields that change without any effect on the response so far (time
    under load, largest strain met); ``invalid``: constructors with parameters that have to be refused; ``skip``:
    check → reason, for one that does not fit the law."""

    model: Any
    amplitude: float
    duration: float = 0.0
    temperature: float | None = None
    elastic: float | None = None
    reloads: bool = False
    symmetry: tuple[np.ndarray, ...] | None = None
    symmetric_tangent: bool = True
    counters: tuple[str, ...] = ()
    invalid: tuple[Callable[[], Any], ...] = ()
    skip: Mapping[str, str] | None = None

    def __post_init__(self) -> None:
        if not (self.amplitude > 0.0 and self.duration >= 0.0):
            raise ValueError("LawCase: amplitude > 0 and duration >= 0 are required")
        if self.elastic is not None and not 0.0 < self.elastic <= self.amplitude:
            raise ValueError("LawCase: elastic must lie in (0, amplitude]")
        if self.reloads and self.elastic is None:
            raise ValueError("LawCase: reloads needs the size of the elastic domain")
        unknown = set(self.skip or ()) - set(CHECKS)
        if unknown:
            raise ValueError(f"LawCase: skip: unknown check {', '.join(sorted(unknown))}")


@dataclass
class LawFinding:
    """One check: the measured ``value``, its ``limit``, ``ok`` (None: does not apply, see ``note``)."""

    value: float | None
    limit: float | None
    ok: bool | None
    note: str = ""


class _Driver:
    """Evaluations of one law for given strains; several points at once."""

    def __init__(self, case: LawCase, steps: int) -> None:
        self.case, self.model, self.steps = case, case.model, int(steps)
        self.finite = self.model.kinematics == "finite"
        self.plane = "stress" if getattr(self.model, "plane_stress", False) else "3d"
        self.dim = 3 if self.plane == "3d" else 2
        self.eye = np.eye(self.dim)
        self._runs: dict[tuple[int, float], dict[str, Any]] = {}

    def path(self, s: float) -> np.ndarray:
        """:func:`strain_path`, in the plane of the law."""
        return strain_path(s)[:self.dim, :self.dim]

    def gradient(self, eps: np.ndarray) -> np.ndarray:
        """Displacement gradients of the strains (n, dim, dim): themselves, or exp ε − 1 for a finite-strain law."""
        if not self.finite:
            return eps
        w, v = np.linalg.eigh(eps)
        return np.asarray((v * np.exp(w)[:, None, :]) @ np.swapaxes(v, 1, 2) - self.eye)

    def step(self, k: int, n: int) -> TimeStep | None:
        c = self.case
        if c.duration == 0.0 and c.temperature is None:
            return None
        dt = c.duration / n
        return TimeStep(k * dt, dt, c.temperature)

    def call(self, H: np.ndarray, state: Any, step: TimeStep | None, tangent: bool = False) -> Any:
        return self.model.evaluate(Kinematics(H, self.model.kinematics, self.plane), None, state,
                                   MaterialRequest(energy=True, tangent=tangent, step=step))

    def strain(self, H: np.ndarray) -> np.ndarray:
        """The strain that is conjugate to the stress of the law."""
        E = 0.5 * (H + np.swapaxes(H, 1, 2))
        return E + 0.5 * np.swapaxes(H, 1, 2) @ H if self.finite else E

    def run(self, n: int, upto: float = 1.0, turn: Sequence[np.ndarray] = (), spin: np.ndarray | None = None,
            amplitude: float | None = None) -> dict[str, Any]:
        """The path in ``n`` steps up to the fraction ``upto`` for 1 + len(turn) points: the path itself and, for each
        rotation in ``turn``, the path turned by it; ``spin`` (n, 3, 3): one more point with F → spin[k] F."""
        m = 1 + len(turn) + (spin is not None)
        amp = self.case.amplitude if amplitude is None else amplitude
        state = self.model.initial_state(m)
        S0, E0 = np.zeros((m, self.dim, self.dim)), np.zeros((m, self.dim, self.dim))
        work, path = 0.0, 0.0
        out: dict[str, Any] = {"S": [], "D": [], "size": 0.0}
        r = None
        for k in range(int(round(n * upto))):
            e = amp * self.path((k + 1) / n)
            eps = np.stack([e, *(R @ e @ R.T for R in turn), *([e] if spin is not None else [])])
            H = self.gradient(eps)
            if spin is not None:
                H[-1] = spin[k] @ (self.eye + H[-1]) - self.eye
            r = self.call(H, state, self.step(k, n))
            S, E = T.voigt_to_stress(r.stress), self.strain(H)
            dw = 0.5 * float(np.sum((S[0] + S0[0]) * (E[0] - E0[0])))
            work, path = work + dw, path + abs(dw)
            if r.dissipation is not None:
                out["D"].append(float(np.asarray(r.dissipation).reshape(-1)[0]))
            S0, E0 = S, E
            out["S"].append(S)
            if r.trial_state is not None:
                state = {a: np.array(b, copy=True) for a, b in r.trial_state.items()}
        assert r is not None
        psi = None if r.energy is None else float(np.asarray(r.energy).reshape(-1)[0])
        return out | {"state": state, "work": work, "path": path, "psi": psi, "H": H,
                      "size": max(float(np.abs(s[0]).max()) for s in out["S"])}

    def plain(self, n: int, upto: float = 1.0) -> dict[str, Any]:
        key = (n, upto)
        if key not in self._runs:
            self._runs[key] = self.run(n, upto)
        return self._runs[key]

    @property
    def size(self) -> float:
        """Largest stress of the path: the scale of every stress difference."""
        return max(float(self.plain(self.steps)["size"]), 1e-300)

    def state_change(self, a: Mapping[str, Any], b: Mapping[str, Any]) -> float:
        """Largest change of a state field relative to its size (at least 1); fields that only count are left out."""
        worst = 0.0
        for k in b:
            x, y = np.asarray(a[k], float), np.asarray(b[k], float)
            if k not in self.case.counters and y.size:
                worst = max(worst, float(np.abs(x - y).max()) / max(1.0, float(np.abs(y).max())))
        return worst


def _rotations(seed: int, count: int, dim: int = 3) -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(count):
        q, _r = np.linalg.qr(rng.normal(size=(dim, dim)))
        out.append(q * np.sign(np.linalg.det(q)) if dim == 3 else q * [1.0, np.sign(np.linalg.det(q))])
    return out


def _na(why: str) -> LawFinding:
    return LawFinding(None, None, None, why)


# ------------------------------------------------------------------------------------------------------ the checks
def _zero(d: _Driver) -> LawFinding:
    st = d.model.initial_state(1)
    r = d.call(np.zeros((1, d.dim, d.dim)), st, d.step(0, d.steps))
    v = float(np.abs(r.stress).max()) / d.size
    if r.trial_state is not None:
        v = max(v, d.state_change(r.trial_state, st))
    return LawFinding(v, 1e-12, v <= 1e-12)


def _initial_tangent(d: _Driver) -> LawFinding:
    r = d.call(np.zeros((1, d.dim, d.dim)), d.model.initial_state(1), d.step(0, d.steps), tangent=True)
    M = T.stiffness_to_mandel(np.asarray(r.tangent[0], float))
    w = np.linalg.eigvalsh(0.5 * (M + M.T))
    skew = float(np.linalg.norm(M - M.T) / np.linalg.norm(M))
    v = float(w.min() / w.max())
    return LawFinding(v, 1e-9, v > 1e-9 and skew <= 1e-12, f"skew part {skew:.1e}")


def _objectivity(d: _Driver) -> LawFinding:
    if not d.finite:
        return _na("small strain: not objective by definition; see the rotation limit of the solver")
    r = d.run(d.steps, spin=np.stack(_rotations(1, d.steps, d.dim)))
    v = max(float(np.abs(s[1] - s[0]).max()) for s in r["S"]) / d.size
    return LawFinding(v, 1e-10, v <= 1e-10)


def _symmetry(d: _Driver) -> LawFinding:
    group = d.case.symmetry
    turn = _rotations(2, 2, d.dim) if group is None else list(group)
    if not turn:
        return _na("no rotation leaves the law unchanged")
    r = d.run(d.steps, turn=turn)
    v = max(float(np.abs(R @ s[0] @ R.T - s[i + 1]).max()) for s in r["S"] for i, R in enumerate(turn)) / d.size
    return LawFinding(v, 1e-10, v <= 1e-10, "isotropic" if group is None else f"{len(turn)} rotations of the group")


def _direction(d: _Driver) -> LawFinding:
    if d.case.symmetry is None:
        return _na("claimed to be isotropic")
    R = _rotations(3, 1, d.dim)[0]
    r = d.run(d.steps, turn=[R])
    v = max(float(np.abs(R @ s[0] @ R.T - s[1]).max()) for s in r["S"]) / d.size
    return LawFinding(v, 1e-3, v > 1e-3)


def _stress_from_energy(d: _Driver) -> LawFinding:
    if d.model.state_fields or not getattr(d.model, "conservative", False):
        return _na("the law has a memory: see the energy balance")
    rng = np.random.default_rng(4)
    worst = 0.0
    for s in (0.2, 0.45, 0.8):
        H = d.gradient(d.case.amplitude * d.path(s)[None])
        S = T.voigt_to_stress(d.call(H, d.model.initial_state(1), None).stress)[0]
        G = rng.normal(size=(d.dim, d.dim)) * d.case.amplitude
        dE = 0.5 * (G + G.T) + (0.5 * (H[0].T @ G + G.T @ H[0]) if d.finite else 0.0)
        best = np.inf
        for h in (1e-4, 1e-5, 1e-6):
            up, down = (float(np.asarray(d.call(H + g * h * G, d.model.initial_state(1), None).energy)[0])
                        for g in (1.0, -1.0))
            best = min(best, abs((up - down) / (2 * h) - float(np.sum(S * dE))))
        worst = max(worst, best / max(abs(float(np.sum(S * dE))), 1e-3 * d.size * d.case.amplitude))
    return LawFinding(worst, 1e-6, worst <= 1e-6)


def _tangents(d: _Driver) -> tuple[float, float, str]:
    """(largest error against differences, largest skew part, where) at four points of the path."""
    n, amp = d.steps, d.case.amplitude
    worst, skew, where = 0.0, 0.0, ""
    for s in (0.05, 0.3, 0.55, 0.8):
        st = d.plain(n, s)["state"]
        k = int(round(n * s))
        H = d.gradient(amp * d.path((k + 0.5) / n)[None])
        step = d.step(k, n)
        C = np.asarray(d.call(H, st, step, tangent=True).tangent[0], float)
        base = T.strain_to_voigt(d.strain(H))[0]

        def stress(v: np.ndarray, state: Any = st, step: TimeStep | None = step) -> np.ndarray:
            E = T.voigt_to_strain(v)
            if d.finite:                                       # F = U(E): the rotation does not matter for S(E)
                w, q = np.linalg.eigh(d.eye + 2.0 * E)
                E = (q * np.sqrt(w)[:, None, :]) @ np.swapaxes(q, 1, 2) - d.eye
            many = {a: np.repeat(np.asarray(b), len(v), axis=0) for a, b in state.items()}
            return np.asarray(d.call(E, many, step).stress, float)
        best = np.inf
        for h in (1e-4 * amp, 1e-5 * amp, 1e-6 * amp):
            up, down = stress(base + h * np.eye(len(base))), stress(base - h * np.eye(len(base)))
            best = min(best, float(np.linalg.norm((up - down).T / (2 * h) - C)))
        err = best / float(np.linalg.norm(C))
        if err > worst:
            worst, where = err, f"largest at {100 * s:g} % of the path"
        skew = max(skew, float(np.linalg.norm(C - C.T) / np.linalg.norm(C)))
    return worst, skew, where


def _tangent(d: _Driver) -> LawFinding:
    v, _, where = _tangents(d)
    return LawFinding(v, 1e-6, v <= 1e-6, where)


def _tangent_symmetric(d: _Driver) -> LawFinding:
    _, v, _ = _tangents(d)
    if not d.case.symmetric_tangent:
        return LawFinding(v, None, None, "not claimed to be symmetric")
    return LawFinding(v, 1e-10, v <= 1e-10)


def _balance(d: _Driver) -> LawFinding:
    one, four = d.plain(d.steps), d.plain(4 * d.steps)
    if one["psi"] is None:
        return _na("the law gives no energy")
    if d.model.state_fields and not one["D"]:
        return _na("the law has a memory and gives no dissipation")
    ref = max(sum(four["D"]), four["path"])
    a, b = ((r["work"] - r["psi"] - sum(r["D"])) / ref for r in (one, four))
    ok = abs(b) <= 0.02 and (abs(b) <= 1e-12 or abs(a) >= 2.0 * abs(b))
    return LawFinding(abs(b), 0.02, ok, f"{abs(a):.1e} with {d.steps} steps, {abs(b):.1e} with {4 * d.steps}")


def _dissipation(d: _Driver) -> LawFinding:
    D = d.plain(d.steps)["D"]
    if not D:
        return _na("no memory" if not d.model.state_fields else "the law gives no dissipation")
    top = max(max(D), 0.0)
    v = min(D) / (top if top > 0.0 else 1.0)
    return LawFinding(v, -1e-10, v >= -1e-10 and (top > 0.0 or v == 0.0))


def _convergence(d: _Driver) -> LawFinding:
    n = d.steps
    S = [d.plain(m, 0.75)["S"][-1][0] for m in (n, 2 * n, 4 * n)]
    a, b = (float(np.abs(S[i] - S[i + 1]).max()) / d.size for i in (0, 1))
    if a <= 1e-10:
        return LawFinding(a, 1e-10, b <= 1e-10, "does not depend on the step")
    ratio = a / b if b > 0.0 else np.inf
    return LawFinding(float(ratio), 1.4, ratio >= 1.4, f"changes {a:.1e} and {b:.1e}")


def _elastic_domain(d: _Driver) -> LawFinding:
    if d.case.elastic is None:
        return _na("no elastic domain claimed")
    r = d.run(16, amplitude=d.case.elastic)
    v = float(np.abs(r["S"][-1]).max()) / max(float(r["size"]), 1e-300)
    v = max(v, d.state_change(r["state"], d.model.initial_state(1)))
    return LawFinding(v, 1e-10, v <= 1e-10)


def _reload(d: _Driver) -> LawFinding:
    if not d.case.reloads or d.case.elastic is None:
        return _na("no elastic unloading claimed")
    n, amp = d.steps, d.case.amplitude
    before = d.plain(n, 0.25)
    if d.state_change(before["state"], d.model.initial_state(1)) == 0.0:
        return LawFinding(None, None, False, "the state did not change on the way there: nothing was tested")
    e = d.path(0.25)
    back = d.call(d.gradient((amp - 0.2 * d.case.elastic) * e[None]), before["state"], d.step(0, n))
    again = d.call(d.gradient(amp * e[None]), back.trial_state, d.step(0, n))
    v = float(np.abs(T.voigt_to_stress(again.stress)[0] - before["S"][-1][0]).max()) / d.size
    v = max(v, d.state_change(back.trial_state, before["state"]), d.state_change(again.trial_state, before["state"]))
    return LawFinding(v, 1e-9, v <= 1e-9)


def _rollback(d: _Driver) -> LawFinding:
    st = d.plain(d.steps, 0.3)["state"]
    kept = {k: np.array(v, copy=True) for k, v in st.items()}
    H = d.gradient(d.case.amplitude * d.path(0.35)[None])
    step = d.step(int(0.3 * d.steps), d.steps)
    first = d.call(H, st, step, tangent=True)
    S, C = np.array(first.stress, copy=True), np.array(first.tangent, copy=True)
    d.call(d.gradient(1.7 * d.case.amplitude * d.path(0.6)[None]), st, step, tangent=True)           # thrown away
    same = all(np.array_equal(np.asarray(st[k]), kept[k]) for k in kept)
    last = d.call(H, st, step, tangent=True)
    ok = same and np.array_equal(last.stress, S) and np.array_equal(last.tangent, C)
    return LawFinding(0.0 if ok else 1.0, 0.0, ok, "" if same else "the committed state was changed")


def _repeatable(d: _Driver) -> LawFinding:
    st = d.plain(d.steps, 0.3)["state"]
    H = d.gradient(d.case.amplitude * d.path(0.35)[None])
    step = d.step(int(0.3 * d.steps), d.steps)
    a, b = (d.call(H.copy(), {k: np.array(v, copy=True) for k, v in st.items()}, step, tangent=True) for _ in range(2))
    ok = np.array_equal(a.stress, b.stress) and np.array_equal(a.tangent, b.tangent)
    return LawFinding(float(np.abs(a.stress - b.stress).max()) / d.size, 0.0, bool(ok))


def _points(d: _Driver) -> LawFinding:
    where = (0.1, 0.3, 0.5, 0.7, 0.9)
    n = d.steps
    states = [d.plain(n, s)["state"] for s in where]
    H = d.gradient(np.stack([d.case.amplitude * d.path(s + 0.5 / n) for s in where]))
    step = d.step(0, n)
    many = d.call(H, {k: np.concatenate([np.asarray(s[k]) for s in states]) for k in states[0]}, step, tangent=True)
    worst = 0.0
    for i, s in enumerate(states):
        one = d.call(H[i:i + 1], s, step, tangent=True)
        worst = max(worst, float(np.abs(one.stress[0] - many.stress[i]).max()) / d.size,
                    float(np.abs(one.tangent[0] - many.tangent[i]).max() / np.abs(one.tangent[0]).max()))
    return LawFinding(worst, 1e-12, worst <= 1e-12)


def _parameters(d: _Driver) -> LawFinding:
    if not d.case.invalid:
        return _na("no invalid parameter sets listed")
    accepted = []
    for i, make in enumerate(d.case.invalid):
        try:
            make()
            accepted.append(str(i))
        except (ValueError, ConstitutiveFailure):
            pass
    return LawFinding(float(len(accepted)), 0.0, not accepted,
                   f"accepted: set {', '.join(accepted)}" if accepted else f"{len(d.case.invalid)} sets refused")


_CHECKS: dict[str, Callable[[_Driver], LawFinding]] = {
    "zero": _zero, "initial tangent": _initial_tangent, "objectivity": _objectivity, "symmetry": _symmetry,
    "direction": _direction, "stress from energy": _stress_from_energy, "tangent": _tangent,
    "tangent symmetric": _tangent_symmetric, "energy balance": _balance, "dissipation": _dissipation,
    "convergence": _convergence, "elastic domain": _elastic_domain, "unload and reload": _reload,
    "rollback": _rollback, "repeatable": _repeatable, "points": _points, "parameters": _parameters}
CHECKS = tuple(_CHECKS)


def check_law(case: LawCase, only: Sequence[str] | None = None, steps: int = 64) -> dict[str, LawFinding]:
    """Every check (or those of ``only``) for the law of ``case``, the path taken in ``steps`` steps (a multiple of 4,
    so that its corners fall on steps). A law that raises where it should not gives a failed finding with the
    message."""
    names = CHECKS if only is None else tuple(only)
    unknown = [n for n in names if n not in _CHECKS]
    if unknown or steps < 8 or steps % 4:
        raise ValueError(f"checks: {', '.join(CHECKS)}; steps: a multiple of 4, at least 8; got {unknown}, {steps!r}")
    d, out = _Driver(case, steps), {}
    for n in names:
        reason = (case.skip or {}).get(n)
        if reason is not None:
            out[n] = _na(reason)
            continue
        try:
            with np.errstate(all="ignore"):
                f = _CHECKS[n](d)
            f.ok = None if f.ok is None else bool(f.ok)
        except (ArithmeticError, ConstitutiveFailure, ValueError, AssertionError, TypeError, KeyError) as e:
            f = LawFinding(None, None, False, f"{type(e).__name__}: {e}"[:200])
        out[n] = f
    return out


def failed_checks(findings: Mapping[str, LawFinding]) -> list[str]:
    """Names of the checks that did not hold."""
    return [n for n, f in findings.items() if f.ok is False]
