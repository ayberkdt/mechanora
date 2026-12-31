"""Parts that touch, part and slide, parts that stand on a rigid floor, and bolts that keep their length once they are
tightened.

**Conditions.** For every node c of the slave face, in the mean of its multiplier over both meshes
(:func:`~toporlogy.fem.mesh.mortar.mortar_pairs`), y_c is the motion of the slave relative to the master, n_c the
outward normal of the slave and g⁰_c the gap at the start ::

    g_c = g⁰_c − n_c·y_c ≥ 0 ,  F_c ≥ 0 ,  F_c g_c = 0 ;     |S_c| ≤ μ F_c ,  S_c = μ F_c Δs/|Δs| where it slides ,

F_c the force with which the faces press on each other (over the area of the node: the pressure), S_c the friction and
Δs the slip since the last state. A floor (:meth:`~toporlogy.fem.mesh.model.ElasticModel.floor`) is a master that does
not move, with one normal for all. A uniform pressure passes across meshes that do not fit.

**Who meets whom.** The faces keep the pairing that they have in the drawing: sliding has to stay small against the
cells. With ``far`` the pairs, their normals and their gaps are made again at the places that the nodes have reached,
x = X + u, and the state is solved again until these places do not move any more (:class:`_Far`). The gap is then that
of the moved faces, g = −n(x)·(A(x) − B(x)) x, so that a pin follows the shape of a cam over any way. The parts
themselves stay in the theory of small strains and small turns; a part that slides far is moved, not turned.

**Condensed.** With all conditions of the model eliminated, u = T z + u₀, and B the rows of all y, K z = f − Bᵀλ. A part
that is held by contact alone makes K singular, so K_ρ = K + BᵀRB is factorised (once), R of the size of the stiffness
of the cells at the face. With τ = λ − R y everything is affine in τ ::

    y = a − C τ ,   λ = τ + R y ,   C = B K_ρ⁻¹ Bᵀ ,

a small dense system on the contacts, whatever the size of the parts, and exact: R changes nothing of the answer. The
laws are solved in it by a Newton method that chooses which nodes touch and which slide (semismooth; without friction it
ends after finitely many steps). With friction it can go round in a circle of such choices. Then a slower method that
cannot takes over for a while (Douglas-Rachford splitting: the elastic parts and the laws of the nodes are solved in
turn, each alone), and Newton's goes on from where it ends. Loads come in steps when there is friction, since friction
remembers the way; a step that does not converge is halved, and doubled again once two of them did.

**Bolts** are rows of the same system, y the shortening of the cut shank. The step that tightens a bolt gives its force.
After that it keeps its length: further loads change its force, and it carries them alone once the plates have parted.

**Order.** A load case stands alone; one that has no state alone, such as a push along a face that nothing presses yet,
is left out and named in ``info["without a state"]``. In a combination the cases come one after the other, in the order
in which they are written: first tighten, then pull. Without friction and with bolts tightened first the order does not
matter. Results of contact do not add up: every combination is calculated for itself.

Not here: parts that yield or turn far while they touch.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.references import cite

__all__ = ["ContactSolution", "ContactState", "ContactStuck", "solve_touching"]

OPEN, STICKS, SLIDES = 0, 1, 2
_ROUNDS = 60               # of the Newton method for one step; without friction as many more as there are conditions,
_AGAIN = 1e-8              # for a thin part that is peeled off opens cell by cell. What rounding may leave at the end
_HALVED = 8                                                                   # times that a step may be halved
_PATIENCE = 15                       # rounds with friction before the slower method is asked, and how often it may be
_ASKED = 4
_MOVED = 20                                                      # times that the pairs are made again within a step
_STAYS = 1e-8                                     # of the size of the parts: the places of the faces are found
_MOST = 6000                                                                  # rows of the condensed system


class ContactStuck(ModelError):
    """The contact equations have no solution that could be found: loads that pull the parts away from each other, or a
    friction that jams."""


@dataclass(frozen=True)
class ContactState:
    """One pair of faces in one state. ``nodes`` (n,) of the slave with their ``places`` and ``normals``, ``area``, the
    normal force ``press`` ≥ 0 and the ``friction`` (n, dim) on the slave, the ``gap``, the ``slip`` (n, dim) of the
    slave since the pair touched, ``status`` (0 open, 1 sticks or touches without friction, 2 slides) and the
    ``pressure``, the mean of force over area on the facets around a node."""

    name: str
    nodes: np.ndarray
    places: np.ndarray
    normals: np.ndarray
    area: np.ndarray
    press: np.ndarray
    friction: np.ndarray
    gap: np.ndarray
    slip: np.ndarray
    status: np.ndarray
    mu: float
    pressure: np.ndarray

    @property
    def force(self) -> np.ndarray:
        """(dim,) of the master on the slave."""
        return np.asarray((self.friction - self.press[:, None] * self.normals).sum(axis=0))

    @property
    def closed(self) -> float:
        """Share of the area that touches."""
        return float(self.area[self.status != OPEN].sum() / self.area.sum())

    @property
    def held(self) -> float:
        """Σ|friction| over μ Σ press: 1 when all of it slides, 0 without friction."""
        top = self.mu * float(self.press.sum())
        return float(np.linalg.norm(self.friction, axis=1).sum()) / top if top > 0.0 else 0.0

    def told(self) -> dict[str, Any]:
        """For a report."""
        i, closed = int(np.argmax(self.pressure)), self.status != OPEN
        return {"normal force": float(self.press.sum()), "force": [float(v) for v in self.force],
                "friction": float(np.linalg.norm(self.friction.sum(axis=0))), "friction used": self.held,
                "largest pressure": float(self.pressure[i]), "at": [float(v) for v in self.places[i]],
                "area": float(self.area[closed].sum()), "closed": self.closed,
                "largest gap": float(self.gap.max()), "deepest": float(max(0.0, -self.gap.min())),
                "slides": float(self.area[self.status == SLIDES].sum() / self.area.sum()),
                "largest slip": float(np.linalg.norm(self.slip[closed], axis=1).max(initial=0.0))}


@dataclass
class ContactSolution(ModelSolution):
    """States with contact. ``touch``: case → pair → :class:`ContactState`; the forces ``F`` have those of the contacts
    and of the tightened bolts in them. ``by``: what solves further combinations."""

    touch: dict[str, dict[str, ContactState]] = field(default_factory=dict)
    by: Any = None

    def combined(self, combinations: Mapping[str, Mapping[str, float]]) -> ContactSolution:
        """With every combination calculated for itself, its cases one after the other."""
        for name in combinations:
            if name in self.names:
                raise ModelError(f"there is a load case {name!r} already")
        self.by.add(combinations)
        return self.by.solution()


class _Entries:
    """A square matrix with few entries in every row, collected bit by bit."""

    def __init__(self, m: int) -> None:
        self.m = m
        self.rows: list[np.ndarray] = []
        self.columns: list[np.ndarray] = []
        self.values: list[np.ndarray] = []

    def add(self, rows: np.ndarray, columns: np.ndarray, values: np.ndarray) -> None:
        self.rows.append(rows)
        self.columns.append(columns)
        self.values.append(values)

    def one(self, at: np.ndarray, right: np.ndarray) -> np.ndarray:
        """Ones on the diagonal; hands the right side through."""
        self.add(at, at, np.ones(len(at)))
        return right

    def matrix(self) -> sp.coo_matrix:
        """Every place once."""
        out = sp.coo_matrix((np.concatenate(self.values), (np.concatenate(self.rows), np.concatenate(self.columns))),
                            shape=(self.m, self.m))
        out.sum_duplicates()
        return out


class _Condensed:
    """The condensed system of a model (module notes) and the states that were calculated with it."""

    def __init__(self, model: ElasticModel, steps: int, pairs: Any = None, like: _Condensed | None = None) -> None:
        """``pairs``: the contacts as they meet now, for the same model as ``like``; default as they are drawn."""
        self.model, self.steps = model, steps
        self.names, F = model.loads()
        self.bolts = list(model.bolts)
        n, d = model.n_total, model.dim
        F = F.copy()
        self.tight = np.zeros((len(self.bolts), len(self.names)))                    # force that a case gives a bolt
        for b, name in enumerate(self.bolts):
            s = model.points[name].first
            self.tight[b], F[s] = F[s].copy(), 0.0
        self.F = F
        rows: list[sp.csr_matrix] = []
        self.pairs, scale, first = [], [], 0
        E = min(float(np.min(v.E)) for v in model.materials)
        for p in model.contacts if pairs is None else pairs:
            many = len(p.nodes)
            frames = [p.normals, *([] if p.mu == 0.0 else [p.tangents[:, a] for a in range(d - 1)])]
            for e in frames:
                rows.append(sp.csr_matrix(sum((sp.diags(e[:, i]) @ _component(p.relative, i, d, n) for i in range(d)),
                                              start=sp.csr_matrix((many, n)))))
            size = E * (np.full(many, model.thickness) if d == 2 and not model.around else np.sqrt(p.area))
            scale += [size] * len(frames)
            self.pairs.append((p, first, len(frames)))
            first += many * len(frames)
        if self.bolts:
            at = np.array([model.points[v].first for v in self.bolts])
            rows.append(sp.csr_matrix((np.ones(len(at)), (np.arange(len(at)), at)), shape=(len(at), n)))
            scale.append(np.full(len(at), E * float(np.ptp(model.mesh.points, axis=0).max()) * 0.1))
        self.bolt_rows = first + np.arange(len(self.bolts))
        self.B = sp.vstack(rows, format="csr")
        self.m = self.B.shape[0]
        if self.m > _MOST:
            raise ModelError(f"{self.m} conditions of contact; more than {_MOST} do not fit into one dense system: "
                             "take a coarser mesh on the slave faces, or smaller faces")
        self.r = np.sqrt(np.concatenate(scale))                                                          # R = r²
        self.red: Any = model.reduce(self.names, locked=False) if like is None else like.red
        self.K: Any = model.stiffness() if like is None else like.K
        Kr: Any = self.red.reduce_matrix(self.K) if like is None else like.Kr
        self.Bz = sp.csr_matrix(sp.diags(self.r) @ (self.B @ self.red.T))                                   # scaled
        self.fact = Factorization(sp.csr_matrix(Kr + self.Bz.T @ self.Bz), "spd")
        self.Kr: Any = Kr
        C = np.zeros((self.m, self.m))
        for a in range(0, self.m, 128):
            C[:, a:a + 128] = self.Bz @ self.fact.solve(np.asarray(self.Bz[a:a + 128].T.todense()))
        self.C = 0.5 * (C + C.T)
        self.U0 = U0 = np.broadcast_to(self.red.u0, F.shape)
        self.b0 = self.r[:, None] * np.asarray(self.B @ U0)
        self.fz = np.asarray(self.red.T.T @ (F - self.K @ U0))
        self.zf = self.fact.solve(self.fz).reshape(self.fz.shape)
        self.a = np.asarray(self.Bz @ self.zf) + self.b0 - self.C @ self.b0
        self.gap0 = np.zeros(self.m)
        for p, i, _ in self.pairs:
            self.gap0[i:i + len(p.nodes)] = p.gap * self.r[i:i + len(p.nodes)]
        self.made: dict[str, dict[str, float]] = {k: {k: 1.0} for k in self.names}
        self._last = np.zeros(0, np.int8)
        self.states: dict[str, dict[str, Any]] = {}
        self.none: dict[str, str] = {}                                                # names without a state, and why
        self.passed: dict[tuple[tuple[str, float], ...], tuple[Any, ...]] = {}        # cases in a row → where they led
        for name in self.names if like is None else ():
            self._try(name)

    # --------------------------------------------------------------------------------------------- one state
    def add(self, combinations: Mapping[str, Mapping[str, float]]) -> None:
        for name, factors in combinations.items():
            unknown = [k for k in factors if k not in self.names]
            if unknown or not factors:
                raise ModelError(f"combination {name!r}: no load case {unknown[0]!r}" if unknown else
                                 f"the combination {name!r} is empty")
            self.made[name] = {k: float(v) for k, v in factors.items()}
            self._try(name)

    def _try(self, name: str) -> None:
        try:
            self.states[name] = self._way(name)
        except ContactStuck as e:
            self.none[name] = str(e)

    def _way(self, name: str) -> dict[str, Any]:
        """The cases of a name one after the other, each in steps. What another name has gone through in the same way
        is not calculated again."""
        slid = any(p.mu > 0.0 for p, _, _ in self.pairs)
        row = list(self.made[name].items())
        done = next((k for k in range(len(row), 0, -1) if tuple(row[:k]) in self.passed), 0)
        w, tau, met, lock, rounds, self._last = self.passed[tuple(row[:done])] if done else (
            np.zeros(len(self.names)), np.zeros(self.m), np.zeros(self.m), np.zeros(len(self.bolts)), 0,
            np.zeros(0, np.int8))
        span = float(np.ptp(self.model.mesh.points, axis=0).max())
        flat = all(float(np.abs(p.gap).max(initial=0.0)) <= 1e-12 * span for p, _, _ in self.pairs)
        for i, (case, factor) in enumerate(row[done:], done):
            c = self.names.index(case)
            pull = self.tight[:, c] * factor
            start, w0, target = met.copy(), w.copy(), w.copy()
            target[c] += factor
            t, step, halved, good = 0.0, 1.0 / (self.steps if slid else 1), 0, 0
            while t < 1.0 - 1e-12:
                now = min(1.0, t + step)
                try:
                    new, info = self._solve(w0 + now * (target - w0), tau, met, pull * now, lock, start)
                except ContactStuck:
                    halved, good = halved + 1, 0
                    step *= 0.5
                    # from nothing, with all faces on each other, a smaller load is the same problem in another scale
                    if halved > _HALVED or flat and t == 0.0 and i == 0:
                        raise
                    continue
                tau, met, t, good = new, info["y"], now, good + 1
                if halved and good == 2:                                             # it goes well again
                    step, halved, good = 2.0 * step, halved - 1, 0
                rounds += info["rounds"]
            w = target
            tightened = pull != 0.0
            lock = np.where(tightened, met[self.bolt_rows], lock)
            self.passed[tuple(row[:i + 1])] = w, tau, met, lock, rounds, self._last
        y = self._y(w, tau)
        return {"w": w, "tau": tau, "y": y, "rounds": rounds, "status": self._last, "by": self, "slid": None}

    def _y(self, w: np.ndarray, tau: np.ndarray) -> np.ndarray:
        return np.asarray(self.a @ w - self.C @ tau)

    @cite("alart_curnier_1991", note="the laws of contact and friction as one equation; from memory")
    def _solve(self, w: np.ndarray, tau: np.ndarray, before: np.ndarray, pull: np.ndarray, lock: np.ndarray,
               _: np.ndarray) -> tuple[np.ndarray, dict[str, Any]]:
        """τ for the loads ``w``, from the last state ``before`` of y. All quantities scaled by r."""
        a, C, m = self.a @ w, self.C, self.m
        x, kappa, far = tau.copy(), 1.0, 0
        seen: set[bytes] = set()
        fresh = not tau.any()                                           # the first guess: what lies on each other holds
        # of the loads, the gaps, the bolts and the last state: loads may have come back to nothing under tight bolts
        size = sum(float(np.abs(v).max(initial=0.0)) for v in (a, self.gap0, pull, lock, before)) + 1e-300
        last, was, since, asked = b"", np.inf, 0, 0
        rubs = any(p.mu > 0.0 for p, _, _ in self.pairs)
        for k in range(_ROUNDS + (0 if any(p.mu > 0.0 for p, _, _ in self.pairs) else min(m, 1000))):
            y = a - C @ x
            lam = x + y
            status = np.zeros(m, np.int8)
            # rows of the Newton system: G_l dλ + G_y dy = −res with dλ = (1 − C) dx, dy = −C dx
            Gl, Gy, res = _Entries(m), _Entries(m), np.zeros(m)
            for p, i, parts in self.pairs:
                n = len(p.nodes)
                at = np.arange(i, i + n)
                trial = lam[at] + kappa * (y[at] - self.gap0[at])
                on = (trial > 0.0) | (fresh and k == 0) & (self.gap0[at] <= 1e-9 * size)
                res[at[on]] = Gy.one(at[on], y[at[on]] - self.gap0[at[on]])
                res[at[~on]] = Gl.one(at[~on], lam[at[~on]])
                status[at[on]] = STICKS
                if parts == 1:
                    continue
                T = i + n * np.arange(1, parts)[:, None] + np.arange(n)                             # (ways, n) rows
                pt = lam[T] + kappa * (y[T] - before[T])
                long = np.linalg.norm(pt, axis=0)
                bound = p.mu * np.maximum(trial, 0.0)
                stick = on & ((long <= bound) | (fresh and k == 0))
                slide = on & ~stick
                for t in T:
                    res[t[stick]] = Gy.one(t[stick], y[t[stick]] - before[t[stick]])
                    res[t[~on]] = Gl.one(t[~on], lam[t[~on]])
                e = pt[:, slide] / long[slide]
                q = bound[slide] / long[slide]
                for u, tu in enumerate(T):
                    r = tu[slide]
                    res[r] = lam[r] - bound[slide] * e[u]
                    Gl.add(r, r, np.ones(len(r)))
                    for v, tv in enumerate(T):
                        D = q * ((u == v) - e[u] * e[v])
                        Gl.add(r, tv[slide], -D)
                        Gy.add(r, tv[slide], -kappa * D)
                    Gl.add(r, at[slide], -p.mu * e[u])
                    Gy.add(r, at[slide], -p.mu * e[u] * kappa)
                status[at[slide]] = SLIDES
            b = self.bolt_rows
            tight = pull != 0.0
            res[b[tight]] = Gl.one(b[tight], lam[b[tight]] + pull[tight] / self.r[b[tight]])
            res[b[~tight]] = Gy.one(b[~tight], y[b[~tight]] - lock[~tight])
            key = status.tobytes()
            off = float(np.abs(res).max())
            again = key == last and off <= _AGAIN * size        # the equations of this choice are solved; once more ...
            here = min(size, float(np.abs(x).max(initial=0.0)) + float(np.abs(y).max(initial=0.0)))
            if off <= 1e-11 * here or (again and off > 0.2 * was):                          # ... as long as that helps
                self._last = status
                return x, {"y": y, "rounds": k}
            last, was = key, off
            if rubs and asked < _ASKED and not again and (key in seen and k > since + 6 or k > since + _PATIENCE):
                x = self._apart(a, x, before, pull, lock, 50 * 4 ** asked)
                last, was, since, asked, seen = b"", np.inf, k, asked + 1, set()
                continue
            if key in seen and k > 6 and not again:                         # the same choice again: another trial force
                kappa, seen = kappa * (0.1 if len(seen) % 2 else 20.0), set()
                if not 1e-6 < kappa < 1e6:
                    break
            seen.add(key)
            own = Gl.matrix()
            J = -np.asarray((own + Gy.matrix()) @ C)                                       # few entries in every row
            J[own.row, own.col] += own.data
            J[np.diag_indices(m)] += 1e-10                         # a part that nothing holds now goes far, not nowhere
            with np.errstate(all="ignore"):
                try:
                    dx = np.linalg.solve(J, -res)
                except np.linalg.LinAlgError:
                    break
            top = float(np.abs(dx).max())
            if not np.isfinite(top):
                break
            if top > 1e4 * size:
                dx, far = dx * (1e4 * size / top), far + 1
                if far > 8:
                    break
            x = x + dx
        raise ContactStuck("the contact has no state that could be found: the loads pull a part away that nothing else "
                           "holds, or let it slide; a support, a bolt, or friction must hold it")

    @cite("lions_mercier_1979", note="the elastic parts and the laws of the nodes, each alone; from memory")
    def _apart(self, a: np.ndarray, x: np.ndarray, before: np.ndarray, pull: np.ndarray, lock: np.ndarray, sweeps: int
               ) -> np.ndarray:
        """τ after so many averaged reflections between y = a − Cτ and the laws of the nodes. Both maps are nonexpansive
        for a given bound on the friction, so this converges where Newton's method goes round; the bound follows the
        pressing force."""
        b, tight = self.bolt_rows, pull != 0.0
        shift = before.copy()
        for p, i, _ in self.pairs:
            shift[i:i + len(p.nodes)] = self.gap0[i:i + len(p.nodes)]
        shift[b[~tight]], shift[b[tight]] = lock[~tight], 0.0
        for _ in range(sweeps):
            s = x + 2.0 * (a - self.C @ x) - shift
            lam = s.copy()
            for p, i, parts in self.pairs:
                n = len(p.nodes)
                lam[i:i + n] = np.maximum(s[i:i + n], 0.0)
                if parts > 1:
                    T = i + n * np.arange(1, parts)[:, None] + np.arange(n)
                    long = np.linalg.norm(s[T], axis=0)
                    lam[T] = s[T] * np.minimum(1.0, p.mu * lam[i:i + n] / np.maximum(long, 1e-300))
            lam[b[tight]] = -pull[tight] / self.r[b[tight]]
            new = 2.0 * lam - s - shift
            still = float(np.abs(new - x).max()) <= 1e-13 * float(np.abs(new).max())
            x = 0.5 * (x + new)
            if still:
                break
        return x

    # ------------------------------------------------------------------------------------------- the solution
    def solution(self) -> ContactSolution:
        m, names = self.model, list(self.states)
        if not names:
            raise ContactStuck("; ".join(f"{k!r}: {v}" for k, v in self.none.items()))
        U, F = np.zeros((m.n_total, len(names))), np.zeros((m.n_total, len(names)))
        touch: dict[str, dict[str, ContactState]] = {}
        worst = 0.0
        for k, name in enumerate(names):
            s = self.states[name]
            by = s["by"]                                                           # the system with its own pairs
            U[:, k], left = by.moved(s["w"], s["tau"], s["y"])
            worst, force = max(worst, left), (s["tau"] + s["y"]) * by.r
            F[:, k] = self.F @ s["w"] - by.B.T @ force
            touch[name] = {p.name: by._state(p, i, parts, s, force, U[:, k]) for p, i, parts in by.pairs}
        thermal: dict[str, np.ndarray] = {}
        for name in names:
            hot = [v * m.thermal[c] for c, v in self.made[name].items() if c in m.thermal]
            if hot:
                thermal[name] = m._sum(hot)
        info = {"method": "direct", "unknowns": self.Kr.shape[0], "factors": "new", "contact conditions": self.m,
                "contact rounds": {k: v["rounds"] for k, v in self.states.items()}, "residual": worst,
                "without a state": dict(self.none)}
        return ContactSolution(m, names, U, F, self.K, self.red, m._group_of(self.red), info, thermal,
                               {k: dict(self.made[k]) for k in names}, touch, self)

    def moved(self, w: np.ndarray, tau: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
        """The displacements (n_total,) that belong to a state, and what is left of the equations."""
        z = self.zf @ w - self.fact.solve(self.Bz.T @ (tau + self.b0 @ w)).ravel()
        fz = self.fz @ w - self.Bz.T @ (tau + y)
        z = z + self.fact.solve(fz - self.Kr @ z).ravel()                       # once more, for the rounding of τ
        left = float(np.abs(fz - self.Kr @ z).max()) / max(float(np.abs(fz).max()), 1e-300)
        return np.asarray(self.red.T @ z + self.U0 @ w), left

    def _state(self, p: Any, i: int, parts: int, s: Mapping[str, Any], force: np.ndarray, u: np.ndarray
               ) -> ContactState:
        n = len(p.nodes)
        at = np.arange(i, i + n)
        T = i + n * np.arange(1, parts)[:, None] + np.arange(n)
        rub = np.zeros((n, self.model.dim))
        on = s["status"][at] != OPEN                                       # what is open carries nothing, no rounding
        for a, t in enumerate(T):
            rub -= (force[t] * on)[:, None] * p.tangents[:, a]
        slip = _along(p, u, self.model) if s["slid"] is None else s["slid"][p.name][p.nodes]
        press = np.maximum(force[at], 0.0) * on
        return ContactState(p.name, p.nodes, p.places, p.normals, p.area, press, rub,
                            p.gap - s["y"][at] / self.r[at], slip, s["status"][at].astype(int), p.mu,
                            np.asarray(p.means @ (press / p.area)))


class _Far(_Condensed):
    """Contacts of which some slide far (module notes, who meets whom). Every step finds its own pairs."""

    def _way(self, name: str) -> dict[str, Any]:
        m, d = self.model, self.model.dim
        slid = any(p.mu > 0.0 for p in m.contacts)
        size = float(np.ptp(m.mesh.points[m.mesh.used_nodes()], axis=0).max())
        w, u, lock, rounds = np.zeros(len(self.names)), np.zeros(m.n_total), np.zeros(len(self.bolts)), 0
        by: _Condensed = self
        tau, y = np.zeros(self.m), np.zeros(self.m)
        way = {p.name: np.zeros((m.mesh.n_nodes, d)) for p in m.contacts}
        for case, factor in self.made[name].items():
            c = self.names.index(case)
            pull = self.tight[:, c] * factor
            w0, target = w.copy(), w.copy()
            target[c] += factor
            t, step, halved = 0.0, 1.0 / (self.steps if slid else 1), 0
            while t < 1.0 - 1e-12:
                now = min(1.0, t + step)
                try:
                    here, new, end, moved, count = self._step(by, w0 + now * (target - w0), tau, y, u, pull * now, lock,
                                                              size)
                except ContactStuck:
                    halved += 1
                    step *= 0.5
                    if halved > _HALVED:
                        raise
                    continue
                for p, _, _ in here.pairs:
                    way[p.name][p.nodes] += _along(p, moved - u, m)
                by, tau, y, u, t, rounds = here, new, end, moved, now, rounds + count
            w = target
            lock = np.where(pull != 0.0, y[by.bolt_rows], lock)
        return {"w": w, "tau": tau, "y": y, "rounds": rounds, "status": by._last, "by": by, "slid": way}

    def _step(self, by: _Condensed, w: np.ndarray, tau: np.ndarray, y: np.ndarray, u: np.ndarray, pull: np.ndarray,
              lock: np.ndarray, size: float) -> tuple[_Condensed, np.ndarray, np.ndarray, np.ndarray, int]:
        """A state under the loads ``w`` after the displacements ``u``, with the pairs at the places it reaches."""
        n, last, rounds = self.model.n, None, 0
        for _ in range(_MOVED):
            x, info = by._solve(w, tau, by.r * np.asarray(by.B @ u), pull, lock, y)
            rounds += info["rounds"] + 1
            now, _left = by.moved(w, x, info["y"])
            if last is not None and float(np.abs(now - last)[:n].max()) <= _STAYS * size:
                return by, x, info["y"], now, rounds
            last, force = now, (x + info["y"]) * by.r
            Y = self.model.mesh.points + now[:n].reshape(-1, self.model.dim)
            try:
                pairs = [p if p.at is None else p.at(Y) for p, _, _ in by.pairs]
            except ValueError as e:
                raise ContactStuck("the faces of a contact have left each other: nothing presses any more") from e
            new = _Condensed(self.model, self.steps, pairs, self)
            tau, y = self._carried(by, new, force, now)
            by = new
        raise ContactStuck("the places where the faces meet do not come to rest: smaller steps, a finer mesh on the "
                           "face that is slid along, or a rounder edge may help")

    def _carried(self, old: _Condensed, new: _Condensed, force: np.ndarray, u: np.ndarray
                 ) -> tuple[np.ndarray, np.ndarray]:
        """A first guess of τ and y for other pairs: the forces go with their nodes."""
        lam = np.zeros(new.m)
        for (p, i, parts), (q, j, _) in zip(old.pairs, new.pairs, strict=True):
            _, a, b = np.intersect1d(p.nodes, q.nodes, return_indices=True)
            for k in range(parts):
                lam[j + k * len(q.nodes) + b] = force[i + k * len(p.nodes) + a]
        lam[new.bolt_rows] = force[old.bolt_rows]
        y = new.r * np.asarray(new.B @ u)
        return lam / new.r - y, y


def _along(p: Any, u: np.ndarray, m: ElasticModel) -> np.ndarray:
    """(n, dim) How the displacements ``u`` move the slave of a pair along the master."""
    s = np.asarray(p.relative @ u[:m.n].reshape(-1, m.dim))
    return np.asarray(s - np.einsum("ni,ni->n", s, p.normals)[:, None] * p.normals)


def _component(R: sp.csr_matrix, i: int, d: int, n: int) -> sp.csr_matrix:
    """Rows over nodes as rows over all unknowns, for the component ``i``."""
    A = sp.coo_matrix(R)
    return sp.csr_matrix((A.data, (A.row, d * A.col + i)), shape=(R.shape[0], n))


def solve_touching(model: ElasticModel, steps: int = 10) -> ContactSolution:
    """All load cases of a model with contacts (:meth:`~toporlogy.fem.mesh.model.ElasticModel.contact`), each for
    itself. ``steps``: in how many steps a case comes when there is friction."""
    far = any(p.at is not None for p in model.contacts)
    return (_Far if far else _Condensed)(model, int(steps)).solution()

