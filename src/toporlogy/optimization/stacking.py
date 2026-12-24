"""Stacking sequences: from a relaxed lay-up to whole plies in an order that a workshop can lay, with a bound on what
any other order could do.

**Design.** A symmetric laminate, or the two symmetric faces of a sandwich, has ``slots`` from the outside to the
middle; every slot takes one entry of a catalogue, for example one ply of 0°, 45°, −45° or 90°, or a group such as
(45, −45). With x_sk = 1 when slot s holds entry k, the section stiffness is linear in x,

    C(x) = C₀ + Σ_s Σ_k x_sk C_sk .

(The transverse shear stiffness is not linear; its part is taken from the last checked laminate.)

**Relaxation.** x_sk may be any share between 0 and 1: every height is a mixture of angles. This is a convex set with
the lamination parameters of :mod:`toporlogy.core.lamination` in it.

**Requirements** are eigenvalues: buckling factors and squares of frequencies. For a given membrane state N the lowest
factor is λ = min over φ of φᵀK(C)φ/(−φᵀK_g(N)φ), a minimum of functions that are linear in C. So for any shape φ

    C(x) : G(φ) ≥ t λ_req g(φ) ,   G(φ) = ∫ e(φ) e(φ)ᵀ dA ,   g(φ) = −φᵀK_g φ ,

is a condition that every lay-up with a margin t has to meet (for a frequency g = (2πf)² φᵀMφ). :class:`StackingSearch`
collects these cuts from the modes of the finite element model. The problem with the cuts,

    max t   subject to the cuts and the rules,   x ∈ {0, 1} (mixed integer) or x ∈ [0, 1] (linear program),

gives a laminate and an upper bound for all others. The laminate is then checked with the complete model, its modes are
added as cuts, the sequence itself is excluded, and so on. When the best margin reaches the bound of the sequences that
are left, none is better: the search ends with a proof and not with a good guess. Two things weaken the proof: N may
depend on the lay-up when the structure is statically indeterminate, and the transverse shear stiffness differs a little
between two lay-ups.

**Rules** (:class:`StackingRules`), linear in x: balance of +θ and −θ, a smallest share of every direction, at most so
many equal plies in a row, a largest change of angle from ply to ply, allowed outer plies. :func:`broken_rules` checks a
finished sequence ply by ply, without the formulation above.

**After rounding** everything is checked again with the real plies: rules, every requirement, and further checks that
the caller gives, such as the strength of the plies.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

from toporlogy.core.laminate import Laminate, Ply, transformed_reduced_stiffness, ply_reduced_stiffness
from toporlogy.core.laminate_section import LaminateSection

__all__ = ["StackingRules", "broken_rules", "Catalogue", "BoundCut", "StackResult", "StackingSearch", "plate_check",
           "shell_check"]


@dataclass(frozen=True)
class StackingRules:
    """Rules of the workshop and of damage tolerance; None or 0 switches one off. ``balanced``: as many +θ as −θ;
    ``min_share``: smallest share of the plies for every direction of the catalogue; ``max_run``: most equal plies in a
    row, across the middle too; ``max_turn``: largest change of angle [degrees] between neighbours; ``outer``: angles
    allowed for the outermost ply."""

    balanced: bool = True
    min_share: float = 0.0
    max_run: int | None = None
    max_turn: float | None = None
    outer: tuple[float, ...] | None = None


def _turn(a: float, b: float) -> float:
    d = abs(a - b) % 180.0
    return min(d, 180.0 - d)


def _same(a: float, b: float) -> bool:
    return _turn(a, b) < 1e-9


def broken_rules(half: Sequence[float], rules: StackingRules, directions: Sequence[float], middle: bool = True
                 ) -> list[str]:
    """What the sequence ``half`` (outside to middle) breaks, in words. ``middle``: its mirror image follows directly,
    as in a solid laminate; False for the face of a sandwich."""
    out, n = [], len(half)
    full = [*half, *half[::-1]] if middle else list(half)
    if rules.balanced:
        for t in sorted({abs((a + 90.0) % 180.0 - 90.0) for a in half} - {0.0, 90.0}):
            p, m = sum(_same(a, t) for a in half), sum(_same(a, -t) for a in half)
            if p != m:
                out.append(f"{p} plies of +{t:g}° and {m} of −{t:g}°")
    for t in directions:
        k = sum(_same(a, t) for a in half)
        if k < rules.min_share * n - 1e-9:
            out.append(f"{k} of {n} plies at {t:g}°, less than {rules.min_share:.0%}")
    if rules.max_run is not None:
        run = longest = 1
        for a, b in zip(full[:-1], full[1:], strict=True):
            run = run + 1 if _same(a, b) else 1
            longest = max(longest, run)
        if longest > rules.max_run:
            out.append(f"{longest} equal plies in a row")
    if rules.max_turn is not None:
        worst = max((_turn(a, b) for a, b in zip(full[:-1], full[1:], strict=True)), default=0.0)
        if worst > rules.max_turn + 1e-9:
            out.append(f"neighbours turned by {worst:g}°")
    if rules.outer is not None and not any(_same(half[0], a) for a in rules.outer):
        out.append(f"outer ply at {half[0]:g}°")
    return out


@dataclass(frozen=True)
class Catalogue:
    """What a slot may hold: ``entries``, groups of angles from the outside to the inside with the same number of plies,
    of the ply ``ply`` (material, thickness, density, expansion; its angle is not used)."""

    ply: Ply
    entries: tuple[tuple[float, ...], ...]

    def __post_init__(self) -> None:
        e = tuple(tuple(float(a) for a in np.atleast_1d(v)) for v in self.entries)
        object.__setattr__(self, "entries", e)
        if len(e) < 1 or len({len(v) for v in e}) != 1 or not e[0]:
            raise ValueError("the entries of a catalogue are groups with the same number of plies")

    @property
    def size(self) -> int:
        """Plies per slot."""
        return len(self.entries[0])

    @property
    def directions(self) -> tuple[float, ...]:
        every = {a % 180.0 for v in self.entries for a in v}
        return tuple(sorted(a if a <= 90.0 else a - 180.0 for a in every))


@dataclass(frozen=True)
class BoundCut:
    """``G`` (8, 8) and ``g`` of one shape (module notes), with ``rest``: the part of its energy outside C : G."""

    G: np.ndarray
    g: float
    rest: float = 0.0
    name: str = ""


@dataclass
class StackResult:
    """``half``: angles from the outside to the middle; ``margin``: smallest factor over the requirements from the
    complete model (≥ 1: all met); ``bound``: no lay-up of the catalogue under these rules has a larger margin;
    ``relaxed``: the same bound for mixtures of angles, the price of whole plies being relaxed − margin; ``margins``:
    by requirement; ``broken``: rules broken (always empty for a result of the search); ``checked``: number of laminates
    that went through the complete model; ``history``: (margin, bound) of every round; ``proven``."""

    half: tuple[float, ...]
    laminate: Laminate
    margin: float
    bound: float
    relaxed: float
    margins: dict[str, float]
    broken: list[str]
    checked: int
    history: list[tuple[float, float]] = field(default_factory=list)
    proven: bool = False
    shares: np.ndarray | None = None


Check = Callable[[LaminateSection], tuple[dict[str, float], list[BoundCut]]]


class StackingSearch:
    """The search of the module notes for ``slots`` slots of ``catalogue`` under ``rules``.

    ``check(section)`` → (margins by requirement, cuts) runs the complete model, for example :func:`shell_check`.
    ``core``: a ply between the two faces of a sandwich."""

    def __init__(self, catalogue: Catalogue, slots: int, rules: StackingRules, check: Check, core: Ply | None = None,
                 shear: str = "energy") -> None:
        if slots < 1:
            raise ValueError("at least one slot is required")
        if catalogue.size > 1 and (rules.max_run is not None or rules.max_turn is not None):
            raise ValueError("max_run and max_turn need a catalogue of single plies")
        self.catalogue, self.slots, self.rules, self.check, self.core, self.shear = (catalogue, slots, rules, check,
                                                                                     core, shear)
        self.n_entries = len(catalogue.entries)
        self.cuts: list[BoundCut] = []
        self.checked: dict[tuple[int, ...], tuple[dict[str, float], np.ndarray]] = {}      # margins, shear stiffness
        t, m = catalogue.ply.thickness, catalogue.size
        half = 0.5 * (core.thickness if core is not None else 0.0) + slots * m * t
        Q = ply_reduced_stiffness(catalogue.ply.material)
        self.parts = np.zeros((slots, self.n_entries, 8, 8))                                       # C_sk
        for s in range(slots):
            for k, v in enumerate(catalogue.entries):
                for j, a in enumerate(v):
                    top = half - (s * m + j) * t
                    Qb = transformed_reduced_stiffness(Q, np.array([a]))[0]
                    self.parts[s, k, :3, :3] += 2.0 * t * Qb
                    self.parts[s, k, 3:6, 3:6] += 2.0 / 3.0 * (top ** 3 - (top - t) ** 3) * Qb
        self.base = np.zeros((8, 8))
        if core is not None:
            Qc = transformed_reduced_stiffness(ply_reduced_stiffness(core.material), np.array([core.angle]))[0]
            self.base[:3, :3], self.base[3:6, 3:6] = core.thickness * Qc, core.thickness ** 3 / 12.0 * Qc

    # -------------------------------------------------------------------------------------- laminates
    def angles(self, choice: Sequence[int]) -> tuple[float, ...]:
        """Angles of one half from the outside to the middle for the entry numbers of the slots."""
        return tuple(a for k in choice for a in self.catalogue.entries[int(k)])

    def laminate(self, choice: Sequence[int]) -> Laminate:
        p, a = self.catalogue.ply, self.angles(choice)

        def ply(v: float) -> Ply:
            return Ply(p.material, v, p.thickness, p.alpha, p.rho)
        lower = [ply(v) for v in a]                                      # the lower half starts with the outer ply
        return Laminate((*lower, *(() if self.core is None else (self.core,)), *lower[::-1]))

    def section(self, choice: Sequence[int]) -> LaminateSection:
        return LaminateSection(self.laminate(choice), self.shear)

    # -------------------------------------------------------------------------------------- the linear problem
    def _rules(self) -> list[tuple[np.ndarray, float, float]]:
        """Rows (slots · entries,) with their lower and upper limits."""
        S, K, r, e = self.slots, self.n_entries, self.rules, self.catalogue.entries
        rows: list[tuple[np.ndarray, float, float]] = []

        def row() -> np.ndarray:
            return np.zeros((S, K))
        for s in range(S):
            a = row()
            a[s] = 1.0
            rows.append((a, 1.0, 1.0))
        count = {t: np.array([sum(_same(v, t) for v in x) for x in e], float) for t in self.catalogue.directions}
        if r.balanced:
            for t in {abs(v) for v in self.catalogue.directions} - {0.0, 90.0}:
                a = row() + count.get(t, np.zeros(K)) - count.get(-t, np.zeros(K))
                rows.append((a, 0.0, 0.0))
        if r.min_share > 0.0:
            for t in self.catalogue.directions:
                rows.append((row() + count[t], np.ceil(r.min_share * S * self.catalogue.size - 1e-9), np.inf))
        if r.max_run is not None:
            for k in range(K):
                for s in range(S - r.max_run):
                    a = row()
                    a[s:s + r.max_run + 1, k] = 1.0
                    rows.append((a, -np.inf, float(r.max_run)))
                inner = r.max_run // 2                                                 # doubled by the mirror image
                if self.core is None and inner < S:
                    a = row()
                    a[S - inner - 1:, k] = 1.0
                    rows.append((a, -np.inf, float(inner)))
        if r.max_turn is not None:
            for s in range(S - 1):
                for i in range(K):
                    far = [j for j in range(K) if _turn(e[i][0], e[j][0]) > r.max_turn + 1e-9]
                    if far:
                        a = row()
                        a[s, i] = 1.0
                        a[s + 1, far] = 1.0
                        rows.append((a, -np.inf, 1.0))
        if r.outer is not None:
            a = row()
            a[0] = [0.0 if any(_same(v[0], o) for o in r.outer) else 1.0 for v in e]
            rows.append((a, 0.0, 0.0))
        return rows

    def solve(self, shear: np.ndarray, whole: bool, time_limit: float = 120.0) -> tuple[np.ndarray, float, bool]:
        """(x (slots, entries), t, optimal) of the problem with the present cuts; ``shear``: (2, 2) block of C."""
        n = self.slots * self.n_entries
        A, lo, hi = [], [], []
        for a, l, h in self._rules():
            A.append(np.append(a.ravel(), 0.0))
            lo.append(l)
            hi.append(h)
        for c in self.cuts:
            size = abs(c.g)
            fixed = float((self.base * c.G).sum() + (shear * c.G[6:, 6:]).sum()) + c.rest
            A.append(np.append(np.einsum("skij,ij->sk", self.parts, c.G).ravel(), -c.g) / size)
            lo.append(-fixed / size)
            hi.append(np.inf)
        for done in self.checked if whole else ():                                      # not again
            a = np.zeros((self.slots, self.n_entries))
            a[np.arange(self.slots), done] = 1.0
            A.append(np.append(a.ravel(), 0.0))
            lo.append(-np.inf)
            hi.append(self.slots - 1.0)
        cost = np.zeros(n + 1)
        cost[-1] = -1.0
        kind = np.append(np.full(n, int(whole)), 0)
        res = milp(cost, constraints=LinearConstraint(sp.csr_matrix(np.array(A)), lo, hi), integrality=kind,
                   bounds=Bounds(np.append(np.zeros(n), -1e6), np.append(np.ones(n), 1e6)),
                   options={"time_limit": time_limit, "mip_rel_gap": 1e-9})
        if res.x is None:
            if self.checked and res.status == 2:                                         # all of them were checked
                return np.zeros((self.slots, self.n_entries)), -np.inf, True
            raise ValueError(f"no sequence of {self.slots} slots satisfies the rules ({res.message})")
        bound = -float(res.mip_dual_bound) if whole and res.mip_dual_bound is not None else float(res.x[-1])
        return res.x[:-1].reshape(self.slots, self.n_entries), bound, bool(res.status == 0)

    # -------------------------------------------------------------------------------------- the search
    def first(self) -> np.ndarray:
        """A sequence that satisfies the rules, without any cut."""
        cuts, self.cuts = self.cuts, []
        try:
            x = self.solve(np.zeros((2, 2)), True)[0]
        finally:
            self.cuts = cuts
        return x.argmax(axis=1)

    def run(self, rounds: int = 60, tol: float = 1e-4, enough: float | None = None) -> StackResult:
        """Rounds of problem and check until the margin is within ``tol`` (relative) of the bound, or until it reaches
        ``enough``, or until the bound falls below ``enough``: then no sequence with this many plies does it. Sequences
        that an earlier call has checked are not checked again: a second call goes on where the first one ended."""
        history: list[tuple[float, float]] = []

        def best() -> tuple[int, ...]:
            return max(self.checked, key=lambda k: min(self.checked[k][0].values()))
        choice = None if self.checked else tuple(int(v) for v in self.first())
        for _ in range(rounds):
            if choice is not None:
                section = self.section(choice)
                margins, cuts = self.check(section)
                self.cuts += cuts
                self.checked[choice] = margins, section.shear_stiffness
            top = best()
            most = min(self.checked[top][0].values())
            x, bound, _ = self.solve(self.checked[top][1], True)
            if choice is not None:
                history.append((min(self.checked[choice][0].values()), bound))
            if most >= bound * (1.0 - tol) or (enough is not None and (most >= enough or bound < enough)):
                break
            choice = tuple(int(v) for v in x.argmax(axis=1))
        x, relaxed, _ = self.solve(self.checked[top][1], False)
        half = self.angles(top)
        broken = broken_rules(half, self.rules, self.catalogue.directions, self.core is None)
        proven = bool(most >= bound * (1.0 - max(tol, 1e-3)))
        margins = self.checked[top][0]
        return StackResult(half, self.laminate(top), most, max(most, float(bound)), relaxed, margins, broken,
                           len(self.checked), history, proven, x)


def plate_check(a: float, b: float, loads: Sequence[tuple[float, float, float]], waves: int = 8) -> Check:
    """The ``check`` of a simply supported plate a × b by classical theory. ``loads``: (N_x, N_y, required factor) with
    compression positive. D₁₆ and D₂₆ are left out, as in the closed form of a specially orthotropic plate,

        λ = [D₁₁α⁴ + 2(D₁₂ + 2D₆₆)α²β² + D₂₂β⁴]/(N_x α² + N_y β²) ,   α = mπ/a ,  β = nπ/b ,  m, n ≤ ``waves``."""
    al, be = (v.ravel() for v in np.meshgrid(np.pi / a * np.arange(1, waves + 1), np.pi / b * np.arange(1, waves + 1),
                                             indexing="ij"))
    G = np.zeros((al.size, 8, 8))
    G[:, 3, 3], G[:, 4, 4] = al ** 4, be ** 4
    G[:, 3, 4] = G[:, 4, 3] = al ** 2 * be ** 2
    G[:, 5, 5] = 4.0 * al ** 2 * be ** 2

    def check(section: LaminateSection) -> tuple[dict[str, float], list[BoundCut]]:
        margins, cuts = {}, []
        for i, (Nx, Ny, need) in enumerate(loads):
            g = (Nx * al ** 2 + Ny * be ** 2) * need
            on = g > 0.0
            if not on.any():
                raise ValueError(f"load {i} does not compress the plate")
            lam = np.einsum("kij,ij->k", G[on], section.matrix) / g[on]
            margins[f"buckling {i}"] = float(lam.min())
            cuts += [BoundCut(x, float(v), 0.0, f"buckling {i}") for x, v in zip(G[on], g[on], strict=True)]
        return margins, cuts

    return check


def shell_check(shell: Any, buckling: Sequence[tuple[Any, float]] = (), frequency: float | None = None,
                n_modes: int = 6, further: Callable[[LaminateSection], dict[str, float]] | None = None,
                strict: bool = True) -> Check:
    """The ``check`` of a :class:`~toporlogy.fem.laminated_shell.LaminatedShell` whose elements all have the section
    that is searched. ``buckling``: pairs (membrane state N as its method ``buckling`` takes it, required factor),
    ``frequency``: lowest allowed frequency [cycles per time]; ``further(section)``: other margins, without cuts, so
    that the bound does not know them. ``strict``: refuse a membrane state that does not buckle the shell; otherwise
    its margin is inf."""
    import torch
    if not buckling and frequency is None:
        raise ValueError("shell_check needs a buckling load or a frequency")

    def form(phi: np.ndarray, C: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """G (k, 8, 8) of the shapes and the rest of φᵀKφ."""
        p = shell._shape_values(phi)
        e = np.einsum("eqij,ejk->eqik", shell.B, p)
        G = np.einsum("eqik,eqjk,eq->kij", e, e, shell.dA)
        whole = shell.stiffness_form(torch.from_numpy(C), phi).numpy()
        return G, whole - np.einsum("kij,ij->k", G, C[0])

    def check(section: LaminateSection) -> tuple[dict[str, float], list[BoundCut]]:
        C = np.broadcast_to(section.matrix, (shell.mesh.ne, 8, 8)).copy()
        margins, cuts = {}, []
        for i, (N, need) in enumerate(buckling):
            lam, phi = shell.buckling(N=N, k=n_modes, C=C)
            name = f"buckling {i}"
            if not lam.size:
                if strict:
                    raise ValueError(f"{name}: this membrane state does not buckle the shell")
                margins[name] = float("inf")
                continue
            margins[name] = float(lam[0]) / need
            G, rest = form(phi, C)
            state = np.array(np.broadcast_to(_state(N, shell), (shell.mesh.ne, 4, 3)))
            g = -shell.geometric_form(torch.from_numpy(state), phi).numpy()
            cuts += [BoundCut(G[k], float(g[k]) * need, float(rest[k]), name) for k in range(lam.size)]
        if frequency is not None:
            if section.mass is None:
                raise ValueError("a frequency needs the density of every ply")
            I = np.broadcast_to(section.mass, (shell.mesh.ne, 3)).copy()
            w, phi = shell.modes(n_modes, C=C, I=I)
            need = (2.0 * np.pi * frequency) ** 2
            margins["frequency"] = float(w[0]) ** 2 / need
            G, rest = form(phi, C)
            g = shell.mass_form(torch.from_numpy(I), phi).numpy() * need
            cuts += [BoundCut(G[k], float(g[k]), float(rest[k]), "frequency") for k in range(w.size)]
        if further is not None:
            margins.update(further(section))
        return margins, cuts

    return check


def _state(N: Any, shell: Any) -> np.ndarray:
    n = np.asarray(N, float)
    return n[:, None] if n.shape == (shell.mesh.ne, 3) else n
