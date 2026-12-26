"""RB4: the response of a part itself, over a whole band, enclosed (prereg RB4_part_response.md)."""
from __future__ import annotations

import itertools
import json
import math
from typing import Any

import numpy as np
import pytest
import scipy.sparse.linalg as spla

import toporlogy.solvers.moment_bounds as mb
from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.fem.elements import D_iso, D_plane_strain, D_plane_stress
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.fem.pixel_response import PixelLoad, _Damped, _Known, part_peak, part_response
from toporlogy.fem.pixel_structure import PixelStructure

RNG = np.random.default_rng
E, RHO, WIDTH = 2.0, 3.0, 0.25
FIRST = 0.5 * math.pi * math.sqrt(E / RHO)                                                                  # of the rod


def rod(n: int) -> PixelStructure:
    """Shear of a strip of length 1, held at one end: u' = 0 at the other but for the load."""
    one = np.ones((n, max(n // 4, 1)))
    return PixelStructure(E * one, RHO * one, 1.0, (1.0, WIDTH), [(0, 0)])


def exact(w: np.ndarray, loss: float = 0.0, ratio: float = 0.0, scale: float = 1.0) -> np.ndarray:
    """Work of a unit traction at the end: tan(kL)/(Ek) for each unit of width; for damping ratios the static value and the modes."""
    w = np.asarray(w, float)
    if ratio:
        lam = scale * ((2 * np.arange(3000) + 1) * FIRST) ** 2
        z = w[:, None] ** 2 / lam
        return np.asarray(WIDTH * ((2.0 / RHO / lam * (1 / (1 - z + 2j * ratio * np.sqrt(z)) - 1)).sum(1) + 1 / (E * scale)))
    k = w * np.sqrt(RHO / (E * scale * (1 + 1j * loss)))
    return np.asarray(WIDTH * np.tan(k) / (k * E * scale * (1 + 1j * loss)))


END = PixelLoad(sides=[(0, 1, [1.0])])


# ---------------------------------------------------------------------------------------------------- without damping
def test_pr1_rod_against_the_closed_form() -> None:
    """Beside, between and above resonances, three grids: enclosed, and of fourth order."""
    at = np.array([1e-3, 0.5, 0.9, 1.1, 1.7, 2.4, 2.8, 3.2, 3.9, 4.6]) * FIRST
    true = exact(at).real
    errors = []
    for n in (8, 16, 32):
        b = np.array([part_response(rod(n), END, w) for w in at])
        assert (b[:, 0] <= true).all() and (true <= b[:, 1]).all()
        errors.append((b[:, 1] - b[:, 0]) / np.abs(true))
    seen = errors[2] > 3e-8                                                                                  # beyond the margin for rounding, 2e-9
    order = np.log2(errors[1][seen] / errors[2][seen])
    print("PR1 distances / true with 8, 16, 32 pixels", *np.round(errors, 8), "orders", order.round(2), sep="\n")
    assert order.min() > 3.5


CASES: dict[str, Any] = {}


def parts(name: str, k: int) -> tuple[PixelStructure, list[PixelLoad]]:
    """Four parts with loads; every pixel divided into k along each axis."""
    def fine(a: Any) -> np.ndarray:
        return np.kron(a, np.ones((k,) * np.ndim(a)))
    if name == "cantilever":
        x = fine(np.ones((8, 2)))
        return PixelStructure(x, x, D_plane_stress(0.3), (4.0, 1.0), [(0, 0)]), [PixelLoad(sides=[(0, 1, [0.0, 1.0])]), PixelLoad(base=[0.0, 1.0]), PixelLoad(body=[1.0, 0.5])]
    if name == "plate with a hole on two feet":
        x = np.ones((8, 4))
        x[3:5, 1:3] = 0.0
        feet = np.array([True, False, False, True])
        x, top = fine(x), fine(np.array([0, 1, 1, 0.0])) > 0
        return PixelStructure(x, x, D_plane_stress(0.3), (2.0, 1.0), [(0, 0, fine(feet) > 0)]), [PixelLoad(sides=[(0, 1, [0.3, 1.0], top)]), PixelLoad(base=[1.0, 0.0])]
    if name == "sandwich":
        two = np.zeros((6, 3))
        two[:, 1] = 1.0
        w = fine(two).astype(int)
        return PixelStructure(np.where(w, 0.05, 1.0), 1.0 + 0 * w, [D_plane_strain(0.3), D_plane_strain(0.45)], (6.0, 1.0), [(0, 0), (0, 1)], w), [PixelLoad(sides=[(1, 1, [0.0, -1.0])])]
    x = fine(np.ones((3, 1, 1)))
    return PixelStructure(x, x, D_iso(0.3), (3.0, 1.0, 1.0), [(0, 0)]), [PixelLoad(sides=[(0, 1, [0.0, 0.6, 0.8])]), PixelLoad(base=[0.0, 0.0, 1.0])]


def test_pr2_parts_and_finer_pixels() -> None:
    """Forces on sides, in the volume and a moving base; static, between and above resonances: every lower bound of one part lies below
    every upper one, whatever the pixels, and the distance falls. Static value against 4-node elements of the library."""
    out = {}
    for name, grids in (("cantilever", (1, 2, 4)), ("plate with a hole on two feet", (1, 2, 4)), ("sandwich", (2, 4, 8)), ("bar in space", (1, 2, 3))):
        w = np.array(parts(name, grids[-1])[0].frequencies(4)).mean(0)
        at = [0.0, 0.7 * w[0], *(0.5 * (a + b) for a, b in itertools.pairwise(w) if b / a > 1.1)]
        b = np.array([[[part_response(p, v, o) for o in at] for v in loads] for p, loads in (parts(name, k) for k in grids)])
        assert (b[..., 0].max(0) <= b[..., 1].min(0)).all()
        width = (b[..., 1] - b[..., 0]) / np.abs(b[-1].mean(-1))
        out[name] = width.max((1, 2)).round(5).tolist()
        assert (width[1] < width[0]).all() and (width[2] < width[1]).all() and width[2].max() < 0.6 * width[1].max()
    p, loads = parts("cantilever", 4)
    d = Domain((64, 16), 1.0 / 16)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3)
    q, y = structural_model(m, 1.0), np.asarray(d.node_coords())
    end = np.flatnonzero(y[:, 0] == y[:, 0].max())
    f = np.zeros(d.ndof)
    f[2 * end + 1] = np.where((y[end, 1] == 0) | (y[end, 1] == 1), 0.5, 1.0) / 16
    q4 = float(f[q.free] @ spla.spsolve(q.K.tocsc(), f[q.free]))
    print("PR2 largest distances", out, "static, cantilever", part_response(p, loads[0], 0.0), "4-node elements", q4)
    assert 0.99 * part_response(p, loads[0], 0.0)[0] < q4 <= part_response(p, loads[0], 0.0)[1]


# ---------------------------------------------------------------------------------------------------- the programme
def spectrum(rng: Any) -> tuple[Any, ...]:
    J = int(rng.integers(2, 6))
    lam = np.cumsum(rng.uniform(0.3, 3.0, J)) + 0.3
    far = lam[-1] + 1.5
    lam, w = np.r_[lam, np.sort(rng.uniform(far, 60 * far, 25))], rng.uniform(0, 1, J + 25) ** 3
    known = [(1 / (v * (1 + 1e-4)), 1 / (v * (1 - 1e-4))) for v in lam[:J]] + [(0.0, 1 / far)]
    ends = np.r_[0.0, lam[:J], far]
    x = np.r_[0.0, *([a + d * (b - a), b - d * (b - a)] for a, b in itertools.pairwise(ends) for d in (0.02, 0.1, 0.35) if a > 0 or d > 0.1)]
    G = np.array([(w / lam / (1 - v / lam)).sum() for v in np.sort(x)])
    return lam, w, known, np.sort(x), G - 1e-4 * np.abs(G), G + 1e-4 * np.abs(G)


def test_pr3_integrals_over_unknown_spectra(monkeypatch: pytest.MonkeyPatch) -> None:
    """150 spectra with 30 lines: the bound of Σ(w/λ)max|h| for random pieces of the band against the sum itself; and the same with a solver
    that returns noise."""
    def excess(seed: int) -> float:
        rng = RNG(seed)
        lam, w, known, x, lo, up = spectrum(rng)
        h = _Damped(float(10 ** rng.uniform(-4, -1)), None) if seed % 2 else _Damped(None, float(10 ** rng.uniform(-4, -1)))
        a = rng.uniform(0.5, 1.0) * lam[len(known) - 2]
        b, n = min(a * rng.uniform(1.0, 1.3), 0.8 / known[-1][1]), int(rng.integers(3))                      # as the tail in use
        true = float((w / lam * h.largest(1 / lam, a, b, n)).sum())
        return mb.MomentBounds(x, known).largest(lo, up, lambda i, t: h.largest(t, a, b, n), lambda i, p, q: h.bend(p, q, a, b, n))[0] / true - 1.0
    e = np.array([excess(s) for s in range(150)])
    print("PR3 bound / sum - 1: smallest", e.min(), "median", np.median(e), "largest", e.max())
    assert e.min() >= 0.0 and np.median(e) < 1e-2
    true_solver = mb.sopt.linprog

    def noisy(*args: Any, **kw: Any) -> Any:
        out = true_solver(*args, **kw)
        if out.x is not None:
            out.x = out.x * RNG(1).uniform(0.9, 1.1, out.x.shape)
        return out
    monkeypatch.setattr(mb.sopt, "linprog", noisy)
    e = np.array([excess(s) for s in range(30)])
    print("PR3 with noise", e.min(), np.median(e), e.max())
    assert e.min() >= 0.0


# ---------------------------------------------------------------------------------------------------- with damping
BANDS = ((0.5, 1.5), (0.5, 3.5), (1.3, 2.7), (2.2, 5.5))


@pytest.mark.parametrize("damping", [{"loss": 0.02}, {"loss": 0.002}, {"ratio": 0.01}])
def test_pr4_peaks_of_the_rod(damping: dict[str, float]) -> None:
    """Displacement, velocity and acceleration, a resonance in the band, two, none, two higher ones: the largest exact response on 30 000
    frequencies lies between the bounds, and these are close to each other."""
    p, half = rod(16), damping.get("loss", 0.0) or 2 * damping["ratio"]
    out = []
    for a, b in BANDS:
        o = np.unique(np.r_[np.linspace(a, b, 6001), np.clip(np.outer([1, 3, 5], 1 + half * np.linspace(-1.5, 1.5, 4001)).ravel(), a, b)]) * FIRST
        H = np.abs(exact(o, **damping))
        for n, kind in enumerate(("displacement", "velocity", "acceleration")):
            r, true = part_peak(p, END, a * FIRST, b * FIRST, kind=kind, **damping), float((H * o ** n).max())
            out.append((a, b, kind[:4], r.lower / true - 1, r.upper / true - 1, len(r.points)))
            assert r.lower <= true * (1 + 1e-9) and true <= r.upper and r.upper <= 1.05 * r.lower
    print("PR4", damping, "(band over the first frequency, kind, lower / true - 1, upper / true - 1, solutions)", *out, sep="\n")


def test_pr5_polygons() -> None:
    """The response of the rod at 41 frequencies of 24 random pieces lies between the smallest and the largest distance of its polygon."""
    k, rng, seen = _Known(rod(16), [END], (0.5 * FIRST, 3.6 * FIRST), 4), RNG(5), []
    for i in range(24):
        damping = {"loss": float(10 ** rng.uniform(-3, -0.5))} if i % 2 else {"ratio": float(10 ** rng.uniform(-3, -0.7))}
        a = rng.uniform(0.5, 3.4) * FIRST
        b, n = a * (1 + 10 ** rng.uniform(-4, -1.3)), int(rng.integers(3))
        near, far = k.polygon(_Damped(damping.get("loss"), damping.get("ratio")), a * a, b * b, n)
        o = np.linspace(a, b, 41)
        H = np.abs(exact(o, **damping)) * o ** n
        seen.append((near / H.min(), far / H.max()))
        assert near <= H.min() * (1 + 1e-7) and H.max() <= far * (1 + 1e-7)
    print("PR5 (near / least, far / largest)", np.round(seen, 3).tolist())
    assert np.median(np.array(seen)[:, 1]) < 1.1


def test_pr6_from_the_base_to_the_tip() -> None:
    """Cantilever with a loss factor of 0.02, force at the tip and moving base, tip and base to tip, first and second resonance: the
    enclosures of three grids have a common point, a mesh of 4-node elements of the size of the pixels lies outside, and a fine one inside."""
    out: dict[Any, Any] = {}
    w = np.array(parts("cantilever", 4)[0].frequencies(2)).mean(0)
    for k in (1, 2, 4):
        p, (tip, base, _) = parts("cantilever", k)
        for i, (load, place) in enumerate(((tip, None), (base, tip))):
            for j in (0, 1):
                r = part_peak(p, load, 0.85 * w[j], 1.15 * w[j], loss=0.02, place=place, rtol=0.02)
                out[k, i, j] = (r.lower, r.upper)
    b = np.array([[[out[k, i, j] for j in (0, 1)] for i in (0, 1)] for k in (1, 2, 4)])
    print("PR6 upper / lower - 1 (grids, case, resonance)", (b[..., 1] / b[..., 0] - 1).round(4).tolist())
    assert (b[..., 0].max(0) <= b[..., 1].min(0)).all() and (b[1:, ..., 1] / b[1:, ..., 0] < 1.05).all()
    # the same quantity from the modes of 4-node elements
    q4 = {}
    for n in (8, 64):
        d = Domain((n, n // 4), 4.0 / n)
        m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3)
        s, y = structural_model(m, 1.0), np.asarray(d.node_coords())
        end = np.flatnonzero(y[:, 0] == y[:, 0].max())
        f = np.zeros(d.ndof)
        f[2 * end + 1] = np.where((y[end, 1] == 0) | (y[end, 1] == 1), 0.5, 1.0) * 4.0 / n
        lam, X = m.solve_numpy(np.ones(n * n // 4), np.ones(n * n // 4), 12)
        c = (X.T @ f[s.free]) ** 2
        o = np.linspace(0.85, 1.15, 20001) * w[0]
        q4[n] = float(np.abs((c / (lam * (1 + 0.02j) - o[:, None] ** 2)).sum(1)).max())
    print("PR6 tip, first resonance: enclosures", b[:, 0, 0].tolist(), "4-node elements, 8 and 64 along the beam", q4)
    assert not b[2, 0, 0, 0] <= q4[8] <= b[2, 0, 0, 1] and 0.99 * b[2, 0, 0, 0] <= q4[64] <= 1.01 * b[2, 0, 0, 1]


def test_pr7_scatter_of_the_modulus() -> None:
    """The rod with 0.9 to 1.1 times its modulus: the exact response for 41 moduli and 3000 frequencies; the resonance is outside of the band for
    the nominal modulus."""
    p, a, b, out = rod(16), 0.5 * FIRST, 0.97 * FIRST, []
    o = np.linspace(a, b, 3000)
    for n, kind in enumerate(("displacement", "velocity", "acceleration")):
        true = max(float((np.abs(exact(o, loss=0.01, scale=s)) * o ** n).max()) for s in np.linspace(0.9, 1.1, 41))
        r, nominal = part_peak(p, END, a, b, loss=0.01, kind=kind, scatter=(0.9, 1.1)), part_peak(p, END, a, b, loss=0.01, kind=kind)
        out.append((kind, r.lower / true - 1, r.upper / true - 1, r.scale, r.upper / nominal.upper))
        assert r.lower <= true * (1 + 1e-6) and true <= r.upper <= 1.05 * true and 0.9 <= r.scale <= 1.1
    print("PR7 (kind, lower / true - 1, upper / true - 1, modulus, worst / nominal)", *out, sep="\n")


def test_pr8_refusals() -> None:
    """What cannot be bounded is refused."""
    p, x = rod(4), np.ones((8, 4))
    for wrong, words in (({"loss": 0.01, "ratio": 0.01}, "damping ratio"), ({}, "damping ratio"), ({"ratio": 0.8}, "damping ratio"), ({"loss": 0.01, "kind": "jerk"}, "kind"),
                         ({"loss": 0.01, "scatter": (1.1, 1.2)}, "scatter")):
        with pytest.raises(ValueError, match=words):
            part_peak(p, END, 0.5 * FIRST, 1.5 * FIRST, **wrong)
    with pytest.raises(ValueError, match="lo < hi"):
        part_peak(p, END, 2.0, 1.0, loss=0.1)
    with pytest.raises(ValueError, match="too large"):
        part_peak(p, END, 0.5 * FIRST, 40 * FIRST, loss=0.1)
    with pytest.raises(ValueError, match="not held"):
        part_peak(PixelStructure(x, x, 1.0, (1.0, 1.0), []), END, 1.0, 2.0, loss=0.1)
    with pytest.raises(ValueError, match="on which side of a resonance"):
        part_response(p, END, FIRST * (1 + 1e-7))
    with pytest.raises(ValueError, match="moves nothing"):
        part_peak(p, PixelLoad(sides=[(0, 0, [1.0])]), 0.5 * FIRST, 1.5 * FIRST, loss=0.1)
    with pytest.raises(ValueError, match="not held"):
        part_response(PixelStructure(x, x, 1.0, (1.0, 1.0), []), END, 0.0)
    x[-1] = 0.0
    with pytest.raises(ValueError, match="without material"):
        part_response(PixelStructure(x, x, 1.0, (1.0, 1.0), [(0, 0)]), END, 0.0)
    y = np.ones((8, 4))
    for i in (2, 3):
        y[i] = [(i + j) % 2 for j in range(4)]                                                               # the end hangs on corners
    with pytest.raises(ValueError, match="not held"):
        part_peak(PixelStructure(y, y, D_plane_stress(0.3), (2.0, 1.0), [(0, 0)]), PixelLoad(sides=[(0, 1, [0.0, 1.0])]), 0.1, 0.5, loss=0.1)


# ---------------------------------------------------------------------------------------------------- moving base, meshes, study files
def test_pr9_absolute_acceleration() -> None:
    """The rod on a base that moves with a unit acceleration: at the end 1/cos(kL), k complex; with a scatter of the modulus as well."""
    p, base, out = rod(16), PixelLoad(base=[1.0]), []
    for a, b in ((0.3, 0.8), (0.5, 1.5), (1.2, 2.6), (2.2, 5.5)):
        for scatter in ((1.0, 1.0), (0.85, 1.1)):
            o = np.unique(np.r_[np.linspace(a, b, 4001), np.clip(np.outer([1, 3, 5], 1 + np.linspace(-0.04, 0.04, 2001)).ravel(), a, b)]) * FIRST
            true = max(float(np.abs(WIDTH / np.cos(o * np.sqrt(RHO / (E * s * (1 + 0.02j))))).max()) for s in np.linspace(*scatter, 1 if scatter[0] == 1 else 41))
            r = part_peak(p, base, a * FIRST, b * FIRST, loss=0.02, kind="acceleration", place=END, scatter=scatter)
            out.append((a, b, scatter, r.lower / true - 1, r.upper / true - 1))
            assert r.lower <= true * (1 + 1e-9) and true <= r.upper * (1 + 1e-9) and r.upper <= 1.05 * true
    print("PR9 (band, scatter, lower / true - 1, upper / true - 1)", *out, sep="\n")


def test_pr10_from_a_mesh() -> None:
    """Supports, patches and thickness of a grid of elements: the same part as built by hand; what a continuum does not feel is refused."""
    x = np.ones((8, 4))
    x[3:5, 1:3] = 0.0
    d = Domain((8, 4), 0.25, thickness=2.0)
    y = np.asarray(d.node_coords())
    feet = np.flatnonzero((y[:, 0] == 0) & ((y[:, 1] <= 0.25) | (y[:, 1] >= 0.75)))
    C, fixed, end = D_plane_stress(0.3), d.dofs(feet), np.flatnonzero((y[:, 0] == 2) & (y[:, 1] >= 0.25) & (y[:, 1] <= 0.75))
    p = PixelStructure.from_grid(d, x > 0, np.full(32, 1.0), np.full(32, 1.0), C, fixed)
    q = PixelStructure(2 * x, 2 * x, C, (2.0, 1.0), [(0, 0, np.array([True, False, False, True]))])
    v, w = PixelLoad.patch(d, x > 0, end, [0.0, 3.0]), PixelLoad(sides=[(0, 1, [0.0, 6.0], np.array([False, True, True, False]))])
    a, b = (np.array([part_response(s, f, o) for o in (0.0, 0.2)]) for s, f in ((p, v), (q, w)))
    print("PR10", a.tolist(), v._total(p))
    assert np.array_equal(np.array(p.frequencies(3)), np.array(q.frequencies(3))) and np.allclose(a, b, rtol=1e-12) and np.allclose(v._total(p), [0.0, 3.0])
    for bad, words in ((d.dofs([0]), "single nodes"), (d.dofs(feet, 0), "single nodes")):
        with pytest.raises(ValueError, match=words):
            PixelStructure.from_grid(d, x > 0, np.ones(32), np.ones(32), C, bad)
    with pytest.raises(ValueError, match="filled in part"):
        PixelStructure.from_grid(Domain((8, 4), 0.25, frac=np.where(x > 0, 0.5, 1.0)), x > 0, np.ones(32), np.ones(32), C, fixed)
    with pytest.raises(ValueError, match="no side"):
        PixelLoad.patch(d, x > 0, end[:1], [0.0, 1.0])


def test_pr11_study_files(tmp_path: Any) -> None:
    """``part: true`` in the steps modal_report and frequency_response: the numbers of a direct call, in the files; the limit is held against the
    part; refusals."""
    at_end, steps = {"type": "plane", "axis": "x", "at": "max"}, []
    common = {"type": "frequency_response", "band": [0.004, 0.02], "watch_at": at_end, "watch": "y", "loss_factor": 0.03, "part": True}
    steps += [{"type": "modal_report", "n_modes": 3, "part": True}, {**common, "force_at": at_end, "force": "y", "kind": "displacement"}, {**common, "base": "y", "limit": 1.0}]

    def setup(post: list[dict[str, Any]]) -> Any:
        return build_setup({"domain": {"type": "box", "shape": [16, 4], "h": 0.25}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0},
                            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
                            "load_cases": [{"loads": [{"type": "force", "where": at_end, "force": [0.0, 1.0]}]}], "chain": [], "optimizer": "mma", "run": {"max_iter": 1},
                            "objective": "compliance", "constraints": [{"response": "volume", "upper": 1.0}], "post": post})
    s = setup(steps)
    res = s.study.run(x0=np.ones(64), max_iter=1)
    m, f, b = (step[1](res, s.study, tmp_path) for step in s.post)
    x = np.ones((16, 4))
    p, tip = PixelStructure(x, x, D_plane_stress(0.3), (4.0, 1.0), [(0, 0)]), PixelLoad(sides=[(0, 1, [0.0, 1.0])])
    lo, hi = 0.004 * 2 * math.pi, 0.02 * 2 * math.pi
    r, t = part_peak(p, tip, lo, hi, loss=0.03, place=tip), part_peak(p, PixelLoad(base=[0.0, 1.0]), lo, hi, loss=0.03, kind="acceleration", place=tip)
    print("PR11", m["summary"], "|", f["summary"], "|", b["summary"])
    assert np.allclose(np.array(m["part_hz"]).T * 2 * math.pi, p.frequencies(3)) and np.allclose([f["part"]["lower"], f["part"]["upper"]], [r.lower, r.upper], rtol=1e-9)
    assert np.allclose([b["part"]["lower"], b["part"]["upper"]], [t.lower, t.upper], rtol=1e-9) and b["passed"] is False
    assert json.loads((tmp_path / "frequency_response.json").read_text(encoding="utf-8"))["part"]["upper"] == b["part"]["upper"]
    assert abs(f["upper"] / f["part"]["upper"] - 1) < 0.1 and f["part"]["lower"] <= f["part"]["upper"] <= 1.05 * f["part"]["lower"]
    with pytest.raises((ConfigError, ValueError), match="loss factor only"):
        setup([{**common, "base": "y", "alpha": 0.1}])
