"""How long a part lasts under loads that come again: stresses of its load cases, a programme of their factors, a life
curve of the material.

**Programme.** Blocks one after the other; a block goes n times through a row of states, each with a factor for every
load case, and the whole programme comes again until the part fails. The stress at a place is σ(t) = Σ_c f_c(t) σ_c.
The cycles of the whole programme, those between the blocks included, are counted without writing it out: after its
first pass every further pass of a block closes the same cycles as the block alone when it repeats, so ::

    count(B₁ n₁ times, B₂ n₂ times, …) = Σ_b (n_b − 1) · count(B_b) + count(B₁ B₂ …)

**What is counted.** A number of one material plane, so that it stays one signal when the principal axes turn:

* ``normal``: the normal stress of the plane, with its own mean;
* ``shear``: twice the shear stress of the plane in one direction, with the first invariant I₁ of the stress as mean.

Both are the axial stress of a bar in tension, with its amplitude and its mean, so that a curve from such bars can be
used. The larger damage of the two counts. In torsion the shear is twice the normal stress (Tresca; for ductile metals
√3 is nearer to the tests, and this is on the safe side of it).

**Which plane.** If all states are multiples of one state the worst planes are known: those of the principal stresses
and of the largest shear. Otherwise all planes of a grid (129 normals, for the shear 8 directions on each) and then
smaller and smaller turns of the best of them; that is a search, not a proof. Places are taken in the order of an upper
bound of their damage that holds for every plane, until no other place can be worse than the worst one found.

**Limits.** Elastic stresses and Miner's rule: no effect of the order of the loads, no local yielding, no crack that
grows. The curve must be that of the surface, the temperature and the environment of the part. Smooth stresses at the
nodes; a notch that the mesh does not show is not seen here either.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import Any

import numpy as np

from toporlogy.core.critical_plane import directions
from toporlogy.core.fatigue import LifeCurve, closed_cycles, rainflow

__all__ = ["KINDS", "LoadProgramme", "PartLife", "CycleRow", "largest_amplitude", "part_life", "plane_damage_of",
           "plane_signal"]

KINDS = ("normal", "shear")
_LEVEL, _TURNS, _ROUNDS = 8, 8, 60
_NOTHING = 1e-10                                             # amplitudes below this part of the stress there: rounding
_BATCH, _MOST = 32, 80                                                        # places at a time, and how many times
_FEW = 40                                                              # states: up to here all pairs give a finer bound
_SIZE = 4_000_000                                                             # numbers in one table of histories
_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


@dataclass(frozen=True)
class LoadProgramme:
    """``blocks``: (how many times, factors (states, cases)) for the load ``cases`` (module notes)."""

    cases: tuple[str, ...]
    blocks: tuple[tuple[float, np.ndarray], ...]

    def __post_init__(self) -> None:
        clean = []
        for n, f in self.blocks:
            F = np.atleast_2d(np.asarray(f, float))
            if F.ndim != 2 or F.shape[1] != len(self.cases) or not len(F) or not np.all(np.isfinite(F)):
                raise ValueError("a block has rows of finite factors, one for every load case")
            if not (math.isfinite(n) and n >= 1.0):
                raise ValueError("a block runs once or more often")
            clean.append((float(n), F))
        if not clean or not self.cases:
            raise ValueError("a programme has one block and one load case at least")
        object.__setattr__(self, "blocks", tuple(clean))

    @classmethod
    def of(cls, blocks: Sequence[tuple[float, Mapping[str, Any]]]) -> LoadProgramme:
        """From (how many times, {case: factor or row of factors}); one number holds for all states of its block, and a
        case that a block does not name is not there in it."""
        cases = tuple(dict.fromkeys(c for _, loads in blocks for c in loads))
        out = []
        for n, loads in blocks:
            rows = {c: np.atleast_1d(np.asarray(v, float)) for c, v in loads.items()}
            lengths = sorted({len(v) for v in rows.values() if len(v) > 1})
            if len(lengths) > 1:
                raise ValueError(f"the rows of factors of one block have different lengths: {lengths}")
            T = max([1, *lengths])
            out.append((n, np.column_stack([np.broadcast_to(rows.get(c, np.zeros(1)), T) for c in cases])))
        return cls(cases, tuple(out))

    @cached_property
    def states(self) -> np.ndarray:
        """All states in their order, every block once."""
        return np.concatenate([f for _, f in self.blocks])

    @cached_property
    def passes(self) -> tuple[tuple[float, np.ndarray], ...]:
        """(weight, indices of states) of the rows that are counted, each as if it repeated without end. States on the
        straight way between their neighbours turn nowhere, on no plane, and are left out."""
        def turning(k: int, m: int) -> np.ndarray:
            f = self.states[k:m]
            a, b = f[1:-1] - f[:-2], f[2:] - f[1:-1]
            aa, bb, ab = (a * a).sum(axis=1), (b * b).sum(axis=1), (a * b).sum(axis=1)
            along = (aa == 0.0) | ((ab > 0.0) & (aa * bb - ab * ab <= 1e-28 * aa * bb))
            return k + np.flatnonzero(np.r_[True, ~along, True][:len(f)])
        ends = np.cumsum([0, *(len(f) for _, f in self.blocks)])
        out = [(n - 1.0, turning(int(k), int(m))) for (n, _), k, m in zip(self.blocks, ends, ends[1:], strict=False)
               if n > 1.0 and len(self.blocks) > 1]
        return (*out, (1.0 if len(self.blocks) > 1 else self.blocks[0][0], turning(0, int(ends[-1]))))

    @cached_property
    def one_state(self) -> tuple[np.ndarray, np.ndarray] | None:
        """(g (states,), v (cases,)) if every state is g times the same mixture v of the cases."""
        F = self.states
        k = int(np.argmax(np.abs(F).max(axis=1)))
        v = F[k]
        if not np.any(v):
            return np.zeros(len(F)), v
        g = F @ v / float(v @ v)
        return (g, v) if np.abs(F - g[:, None] * v).max() <= 1e-14 * np.abs(F).max() else None


@dataclass(frozen=True)
class CycleRow:
    """Cycles of one size at the worst place: how many in a programme, between which states, amplitude, mean, the fully
    reversed amplitude that does the same, cycles to failure at it by the prolonged line, its share of the damage."""

    count: float
    states: tuple[int, int]
    amplitude: float
    mean: float
    equivalent: float
    life: float
    share: float


@dataclass(frozen=True)
class PartLife:
    """The worst of the places looked at: its number ``place``, ``damage`` (3,) of one programme (least, by the
    prolonged line, most), the ``kind`` of stress and the plane with its ``normal`` and the ``direction`` of the shear;
    ``cycles`` there; ``searched`` places on all planes, ``bound``: the most damage that any other one can have."""

    place: int
    damage: np.ndarray
    kind: str
    normal: np.ndarray
    direction: np.ndarray
    cycles: tuple[CycleRow, ...]
    searched: int
    bound: float

    @property
    def life(self) -> float:
        """Programmes to failure by the prolonged line."""
        return math.inf if self.damage[1] == 0.0 else 1.0 / float(self.damage[1])


def _on(n: np.ndarray, d: np.ndarray) -> np.ndarray:
    """(…, 6): nᵀσd = w · σ for stresses in the order xx, yy, zz, yz, xz, xy."""
    return np.stack([n[..., i] * d[..., j] + (n[..., j] * d[..., i] if i != j else 0.0) for i, j in _PAIRS], axis=-1)


def _grid(kind: str) -> tuple[np.ndarray, np.ndarray]:
    """Normals and directions (Q, 3) of the first search."""
    n = directions(_LEVEL)
    if kind == "normal":
        return n, n
    a = np.cross(n, np.eye(3)[np.argmin(np.abs(n), axis=1)])
    a /= np.linalg.norm(a, axis=1)[:, None]
    b, q = np.cross(n, a), np.arange(_TURNS) * math.pi / _TURNS
    d = np.cos(q)[None, :, None] * a[:, None] + np.sin(q)[None, :, None] * b[:, None]
    return np.repeat(n, _TURNS, axis=0), d.reshape(-1, 3)


def _count(signal: np.ndarray, mean: np.ndarray | None, floor: np.ndarray, p: LoadProgramme, curve: LifeCurve
           ) -> np.ndarray:
    """(3, S) damage of signals (S, all states); ``mean`` (S, states): what stands for the mean, if not the signal;
    ``floor`` (S,): amplitudes that are none."""
    out = np.zeros((3, len(signal)))
    for weight, on in p.passes:
        x = signal[:, on]
        a, b = closed_cycles(x)
        n, row = (a >= 0) * weight, np.arange(len(x))[:, None]
        m, amplitude = x if mean is None else mean[:, on], 0.5 * np.abs(x[row, a] - x[row, b])
        out += curve.damage(np.where(amplitude <= floor[:, None], 0.0, amplitude), 0.5 * (m[row, a] + m[row, b]), n)
    return out


def _damage(s: np.ndarray, kind: str, n: np.ndarray, d: np.ndarray, p: LoadProgramme, curve: LifeCurve) -> np.ndarray:
    """(3, places, planes) for the states' stresses ``s`` (T, places, 6) on planes (places or 1, planes, 3)."""
    T, P, _ = s.shape
    w = _on(n, d) * (1.0 if kind == "normal" else 2.0)
    Q = w.shape[1]
    out, each = np.empty((3, P, Q)), max(1, _SIZE // (T * Q))
    first = None if kind == "normal" else s[..., :3].sum(axis=-1)                                      # I₁ (T, places)
    floor = _NOTHING * _size(s).max(axis=0)
    for k in range(0, P, each):
        on = slice(k, k + each)
        x = np.einsum("tpv,pqv->pqt", s[:, on], np.broadcast_to(w[on] if len(w) > 1 else w, (len(s[0, on]), Q, 6)),
                      optimize=True)
        m = None if first is None else np.repeat(first[:, on].T, Q, axis=0)
        out[:, on] = _count(x.reshape(-1, T), m, np.repeat(floor[on], Q), p, curve).reshape(3, -1, Q)
    return out


def _size(s: np.ndarray) -> np.ndarray:
    """Norm √(σ:σ) of stresses (…, 6)."""
    return np.asarray(np.sqrt((s[..., :3] ** 2).sum(axis=-1) + 2.0 * (s[..., 3:] ** 2).sum(axis=-1)))


def _bound(s: np.ndarray, p: LoadProgramme, curve: LifeCurve) -> np.ndarray:
    """(places,) more damage than any plane can have: a tensor's normal stress is at most its norm |σ|, twice its shear
    stress √2 |σ| and I₁ √3 |σ|; a row of T states closes T/2 cycles at most."""
    size, out = _size(s), np.zeros(s.shape[1])
    for weight, on in p.passes:
        x = s[on]
        a = math.sqrt(2.0) * _size(x - 0.5 * (x.max(axis=0) + x.min(axis=0))).max(axis=0)
        m = math.sqrt(3.0) * size[on].max(axis=0)
        free = LifeCurve(curve.life, curve.amplitude, curve.mean, curve.ultimate)
        out += free.damage(a[:, None], m[:, None], weight * max(1, len(on) // 2))[1]
    return out


def _finer_bound(s: np.ndarray, p: LoadProgramme, curve: LifeCurve, kinds: Sequence[str]) -> np.ndarray:
    """(places,) as :func:`_bound`, from every pair of states A, B: the normal stress of a plane has at most half the
    largest principal value of A − B as its amplitude and that of (A + B)/2 as its mean, twice the shear stress half the
    difference of the principal values of A − B."""
    out, free = np.zeros(s.shape[1]), LifeCurve(curve.life, curve.amplitude, curve.mean, curve.ultimate)
    for weight, on in p.passes:
        a, b = np.triu_indices(len(on), 1)
        if not len(a):
            continue
        x, most = s[on], np.zeros(s.shape[1])
        for i, j in zip(a, b, strict=True):
            v, middle = np.linalg.eigvalsh(_tensor(x[i] - x[j])), 0.5 * (x[i] + x[j])
            if "shear" in kinds:
                most = np.maximum(most, free.equivalent(0.5 * (v[:, 2] - v[:, 0]), middle[:, :3].sum(axis=1)))
            if "normal" in kinds:
                most = np.maximum(most, free.equivalent(0.5 * np.abs(v).max(axis=1),
                                                        np.linalg.eigvalsh(_tensor(middle))[:, 2]))
        with np.errstate(divide="ignore"):
            out += weight * (len(on) // 2) / free.cycles(most)
    return out


def _refined(s: np.ndarray, kind: str, n: np.ndarray, d: np.ndarray, p: LoadProgramme, curve: LifeCurve
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(damage (3, places), normals, directions) after turning the planes (places, 3) towards more damage."""
    here, step = _damage(s, kind, n[:, None], d[:, None], p, curve)[..., 0], np.full(len(n), 0.2)
    turns = np.array([v for v in np.ndindex(3, 3, 3) if v != (1, 1, 1)], float) - 1.0
    turns /= np.linalg.norm(turns, axis=1)[:, None]
    n, d, row = n.copy(), d.copy(), np.arange(len(n))
    for _ in range(_ROUNDS):
        v = step[:, None, None] * turns[None]
        a = n[:, None] + np.cross(v, n[:, None])
        a /= np.linalg.norm(a, axis=-1)[..., None]
        b = a if kind == "normal" else d[:, None] + np.cross(v, d[:, None])
        if kind != "normal":
            b = b - (a * b).sum(axis=-1)[..., None] * a
            b /= np.linalg.norm(b, axis=-1)[..., None]
        t = _damage(s, kind, a, b, p, curve)
        k = np.argmax(t[1], axis=1)
        up = t[1, row, k] > here[1]
        here[:, up], n[up], d[up] = t[:, row, k][:, up], a[row, k][up], b[row, k][up]
        step *= np.where(up, 0.7, 0.5)                               # smaller after a gain too: no zigzag along a ridge
        if step.max() < 1e-9:
            break
    return here, n, d


def plane_signal(stress: np.ndarray, programme: LoadProgramme, kind: str, normal: np.ndarray, direction: np.ndarray
                 ) -> np.ndarray:
    """(states, …) what a plane sees in every state, from the stresses (cases, …, 6)."""
    w = _on(np.asarray(normal), np.asarray(direction)) * (1.0 if kind == "normal" else 2.0)
    return np.asarray(np.tensordot(programme.states, np.asarray(stress, float) @ w, axes=1))


def plane_damage_of(stress: np.ndarray, programme: LoadProgramme, curve: LifeCurve, found: PartLife,
                    times: float = 1.0) -> np.ndarray:
    """(3,) damage at one place (cases, 6) on the plane of ``found``, with stresses ``times`` as large."""
    s = times * np.einsum("tc,cv->tv", programme.states, np.asarray(stress, float))
    return _damage(s[:, None], found.kind, found.normal[None, None], found.direction[None, None], programme,
                   curve)[:, 0, 0]


def largest_amplitude(stress: np.ndarray, programme: LoadProgramme, most: int = 12) -> np.ndarray | None:
    """(places,) half the largest range that any plane of a place sees, of either kind, for a picture of the part; None
    for a programme with more than ``most`` states that turn."""
    F = programme.states[programme.passes[-1][1]]
    F = np.unique(F, axis=0)
    if len(F) > most:
        return None
    out = np.zeros(np.shape(stress)[1])
    for i, j in zip(*np.triu_indices(len(F), 1), strict=True):
        v = np.linalg.eigvalsh(_tensor(np.einsum("c,cpv->pv", F[i] - F[j], stress)))
        out = np.maximum(out, 0.5 * np.maximum(np.abs(v).max(axis=1), v[:, 2] - v[:, 0]))
    return out


def _tensor(s: np.ndarray) -> np.ndarray:
    A = np.empty((*s.shape[:-1], 3, 3))
    for v, (i, j) in enumerate(_PAIRS):
        A[..., i, j] = A[..., j, i] = s[..., v]
    return A


def _rows(s: np.ndarray, kind: str, n: np.ndarray, d: np.ndarray, p: LoadProgramme, curve: LifeCurve
          ) -> tuple[CycleRow, ...]:
    """The cycles at one place (T, 6) on one plane; those between the same two states together."""
    w = _on(n, d) * (1.0 if kind == "normal" else 2.0)
    x = s @ w
    m = x if kind == "normal" else s[:, :3].sum(axis=1)
    found: dict[tuple[int, int], float] = {}
    for weight, on in p.passes:
        for a, b in zip(*(v[0] for v in closed_cycles(x[on][None])), strict=True):
            if a >= 0:
                key = (int(on[min(a, b)]), int(on[max(a, b)]))
                found[key] = found.get(key, 0.0) + weight
    total = curve.damage([0.5 * abs(x[a] - x[b]) for a, b in found], [0.5 * (m[a] + m[b]) for a, b in found],
                         list(found.values()))[1] if found else 0.0
    out = []
    for (a, b), count in found.items():
        amplitude, mean = 0.5 * abs(x[a] - x[b]), 0.5 * (m[a] + m[b])
        eq = float(curve.equivalent(amplitude, mean))
        N = float(curve.cycles(eq))
        share = 0.0 if not total > 0.0 else 1.0 if N == 0.0 else count / N / float(total)
        out.append(CycleRow(count, (a, b), float(amplitude), float(mean), eq, N, share))
    return tuple(sorted(out, key=lambda v: (-v.share, -v.equivalent)))


def part_life(stress: np.ndarray, programme: LoadProgramme, curve: LifeCurve, kinds: Sequence[str] = KINDS
              ) -> PartLife:
    """The place with the most damage of one programme. ``stress`` (cases, places, 6): stresses of the load cases of the
    programme at every place, in the order xx, yy, zz, yz, xz, xy."""
    S = np.asarray(stress, float)
    if S.ndim != 3 or S.shape[0] != len(programme.cases) or S.shape[2] != 6 or not S.shape[1]:
        raise ValueError(f"stresses (cases, places, 6) are required, got {S.shape}")
    if not kinds or set(kinds) - set(KINDS):
        raise ValueError(f"kinds: some of {', '.join(KINDS)}")
    one = programme.one_state
    searched, bound = S.shape[1], 0.0
    if one is not None:
        i, kind, n, d, damage = _along_one_state(S, one, programme, curve, kinds)
    else:
        i, kind, n, d, damage, searched, bound = _searched(S, programme, curve, kinds)
    s = np.einsum("tc,cv->tv", programme.states, S[:, i])
    return PartLife(i, damage, kind, n, d, _rows(s, kind, n, d, programme, curve), searched, bound)


def _along_one_state(S: np.ndarray, one: tuple[np.ndarray, np.ndarray], p: LoadProgramme, curve: LifeCurve,
                     kinds: Sequence[str]) -> tuple[int, str, np.ndarray, np.ndarray, np.ndarray]:
    """All states are g times one: the count is the same everywhere, only the scale differs."""
    g, v = one
    size, axes = np.linalg.eigh(_tensor(np.einsum("c,cpv->pv", v, S)))
    size = np.where(np.abs(size) <= _NOTHING * np.abs(size).max(axis=1)[:, None], 0.0, size)
    a, m, n = [], [], []
    for weight, on in p.passes:
        x = g[on]
        if np.ptp(x) == 0.0:
            continue
        k = int(np.argmax(x))
        c = rainflow(np.r_[x[k:], x[:k], x[k]])                                       # from the largest state to itself
        a.append(c.amplitude)
        m.append(c.mean)
        n.append(weight * c.count)
    A, M, C = (np.concatenate(q) if q else np.zeros(1) for q in (a, m, n))
    best: tuple[float, int, str, np.ndarray, np.ndarray, np.ndarray] | None = None
    for kind in kinds:
        options = [(size[:, j], size[:, j], axes[:, :, j], axes[:, :, j]) for j in (2, 0)] if kind == "normal" else [
            (size[:, 2] - size[:, 0], size.sum(axis=1), (axes[:, :, 2] + axes[:, :, 0]) / math.sqrt(2.0),
             (axes[:, :, 2] - axes[:, :, 0]) / math.sqrt(2.0))]
        for amplitude, mean, normal, direction in options:
            t = curve.damage(np.abs(amplitude)[:, None] * A, mean[:, None] * M, C)
            i = int(np.argmax(t[1]))
            if best is None or t[1, i] > best[0]:
                best = (float(t[1, i]), i, kind, normal[i], direction[i], t[:, i])
    assert best is not None
    return best[1], best[2], best[3], best[4], best[5]


def _searched(S: np.ndarray, p: LoadProgramme, curve: LifeCurve, kinds: Sequence[str]
              ) -> tuple[int, str, np.ndarray, np.ndarray, np.ndarray, int, float]:
    """Places in the order of their bounds, on all planes of the grid; then the best of them on finer turns."""
    F, bound = p.states, np.empty(S.shape[1])
    each = max(1, _SIZE // (6 * len(F)))
    for k in range(0, S.shape[1], each):
        bound[k:k + each] = _bound(np.einsum("tc,cpv->tpv", F, S[:, k:k + each]), p, curve)
    order = np.argsort(-bound, kind="stable")
    rows: list[tuple[float, int, str, np.ndarray, np.ndarray]] = []
    top, done = 0.0, 0
    for turn in range(_MOST):
        if turn == 1 and max(len(on) for _, on in p.passes) <= _FEW:
            left = order[done:]
            left = left[bound[left] >= top]
            for k in range(0, len(left), each):
                on = left[k:k + each]
                bound[on] = np.minimum(bound[on], _finer_bound(np.einsum("tc,cpv->tpv", F, S[:, on]), p, curve, kinds))
            order = np.concatenate([order[:done], order[done:][np.argsort(-bound[order[done:]], kind="stable")]])
        on = order[done:done + _BATCH]
        if not len(on) or bound[on[0]] < top:
            break
        s = np.einsum("tc,cpv->tpv", F, S[:, on])
        for kind in kinds:
            n, d = _grid(kind)
            t = _damage(s, kind, n[None], d[None], p, curve)[1]
            for q in range(len(on)):
                k = int(np.argmax(t[q]))
                rows.append((float(t[q, k]), int(on[q]), kind, n[k], d[k]))
                others = np.where(np.abs(n @ n[k]) > math.cos(math.radians(25.0)), -1.0, t[q])     # another hill
                j = int(np.argmax(others))
                rows.append((float(others[j]), int(on[q]), kind, n[j], d[j]))
        top, done = max(top, max(r[0] for r in rows)), done + len(on)
    rest = float(bound[order[done]]) if done < len(order) else 0.0
    rows = [r for r in sorted(rows, key=lambda r: -r[0]) if r[0] >= 0.5 * top][:4 * _BATCH]
    best: tuple[int, str, np.ndarray, np.ndarray, np.ndarray] | None = None
    for kind in dict.fromkeys(r[2] for r in rows):
        own = [r for r in rows if r[2] == kind]
        i = np.array([r[1] for r in own])
        t, n, d = _refined(np.einsum("tc,cpv->tpv", F, S[:, i]), kind, np.array([r[3] for r in own]),
                           np.array([r[4] for r in own]), p, curve)
        k = int(np.argmax(t[1]))
        if best is None or t[1, k] > best[4][1]:
            best = (int(i[k]), kind, n[k], d[k], t[:, k])
    assert best is not None
    return (*best, done, rest)
