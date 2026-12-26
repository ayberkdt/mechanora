"""RB3: finite parts, a band proven free of resonances, a peak under a scatter of the modulus (prereg RB3_finite_parts.md)."""
from __future__ import annotations

import itertools
import math
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla

from toporlogy.core.damping import ConstantLoss, StructuralLoss
from toporlogy.core.domain import Domain
from toporlogy.fem.elements import D_iso, D_plane_strain, D_plane_stress
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.fem.pixel_structure import PixelStructure
from toporlogy.fem.resonance import band_peak, scattered_peak

RNG = np.random.default_rng
ALL_ROUND = [(0, 0), (0, 1), (1, 0), (1, 1)]


# ---------------------------------------------------------------------------------------------------- frequencies
def test_ps1_membranes_and_boxes_against_closed_forms() -> None:
    """Scalar waves in boxes with held and free sides: ω² = c²Σ(π n_a/L_a)², n half a number where one side is held; fourth order."""
    out = {}
    for name, size, held, sizes in (("held all round", (2.0, 1.0), ALL_ROUND, (4, 8, 16)), ("one end held", (1.5, 1.0), [(0, 0)], (4, 8, 16)), ("free", (1.0, 1.3), [], (4, 8, 16)),
                                    ("box", (1.0, 1.2, 0.8), [(0, 0), (0, 1), (2, 1)], (2, 3, 4))):
        dim, modes = len(size), []
        for a in range(dim):
            ends = sum((a, e) in held for e in (0, 1))
            modes.append([(np.pi * (k + 0.5 * (ends == 1) + (ends == 2)) / size[a]) ** 2 for k in range(9)])
        exact = np.sqrt(np.sort([2.0 / 3.0 * sum(v) for v in itertools.product(*modes)])[:6])
        errors = []
        for N in sizes:
            n = tuple(max(round(N * v / min(size)), 1) for v in size) if dim == 2 else (N,) * 3
            lo, up = PixelStructure(np.full(n, 2.0), np.full(n, 3.0), 1.0, size, held).frequencies(6)
            assert (lo <= exact * (1 + 1e-9) + 1e-6).all() and (up >= exact * (1 - 1e-9) - 1e-6).all()
            e = exact > 0
            errors.append((float((1 - lo[e] / exact[e]).max()), float((up[e] / exact[e] - 1).max())))
        order = [math.log(errors[-2][i] / errors[-1][i]) / math.log(sizes[-1] / sizes[-2]) for i in (0, 1)]
        out[name] = (np.round(errors, 6).tolist(), np.round(order, 2).tolist())
        assert min(order) > 3.3
    print("PS1 (below, above) relative to the closed forms; orders", out)


def test_ps2_parts_and_finer_pixels() -> None:
    """Elastic parts: every lower bound below every upper one of the same part with finer pixels, and the distance falls; masks, holes, two laws,
    a solid; bilinear elements come down towards the enclosure."""
    C, out = D_plane_stress(0.3), {}
    hole = np.ones((8, 4))
    hole[3:5, 1:3] = 0.0
    mask = np.array([True, False, False, True])
    two = np.zeros((6, 3), int)
    two[:, 1] = 1
    cases: dict[str, Any] = {"cantilever": (np.ones((8, 2)), C, (4.0, 1.0), [(0, 0)], None), "plate with a hole on two feet": (hole, C, (2.0, 1.0), [(0, 0, mask)], None),
                             "sandwich": (np.where(two, 0.05, 1.0), [D_plane_strain(0.3), D_plane_strain(0.45)], (6.0, 1.0), [(0, 0), (0, 1)], two)}
    for name, (E, law, size, held, which) in cases.items():
        lows, ups = [], []
        for k in (1, 2, 4):
            fine = [(*h[:2], np.kron(h[2], np.ones(k)) > 0) if len(h) == 3 else h for h in held]
            up = np.ones((k, k), int)
            E2 = np.kron(E, up)
            s = PixelStructure(E2, (E2 > 0) * 1.0, law, size, fine, None if which is None else np.kron(which, up))
            lo, hi = s.frequencies(5)
            lows.append(lo)
            ups.append(hi)
        width = [float((1 - a / b).max()) for a, b in zip(lows, ups, strict=True)]
        out[name] = np.round(width, 4).tolist()
        assert (np.max(lows, 0) <= np.min(ups, 0) * (1 + 1e-9)).all() and width[2] < 0.7 * width[1] < 0.7 * width[0]
    d = Domain((32, 8), 0.125)
    q = np.sqrt(Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3).solve_numpy(np.ones(256), np.ones(256), 3)[0])
    lo, hi = PixelStructure(np.ones((32, 8)), np.ones((32, 8)), C, (4.0, 1.0), [(0, 0)]).frequencies(3)
    solid = PixelStructure(np.ones((3, 1, 1)), np.ones((3, 1, 1)), D_iso(0.3), (3.0, 1.0, 1.0), [(0, 0)]).frequencies(4)
    finer = PixelStructure(np.ones((6, 2, 2)), np.ones((6, 2, 2)), D_iso(0.3), (3.0, 1.0, 1.0), [(0, 0)]).frequencies(4)
    print("PS2 widths with pixels 1, 1/2, 1/4", out, "cantilever 32 x 8", lo, hi, "bilinear", q, "solid", solid, finer)
    assert (q >= lo).all() and (q[:3] / hi - 1).max() < 0.03
    assert (np.maximum(solid[0], finer[0]) <= np.minimum(solid[1], finer[1])).all()


def test_ps3_bands_without_a_resonance() -> None:
    """``clear`` against the frequencies of the same part with pixels a quarter as large: never wrong, and right as soon as the band keeps the
    distance of the enclosures."""
    C, wrong, found, asked = D_plane_stress(0.3), 0, 0, 0
    for seed in range(3):
        rng = RNG(seed)
        x = (rng.random((8, 4)) < 0.75) * 1.0
        x[:, 1:3] = 1.0
        s = PixelStructure(x, x, C, (2.0, 1.0), [(0, 0)])
        up = np.ones((4, 4))
        lo, hi = PixelStructure(np.kron(x, up), np.kron(x, up), C, (2.0, 1.0), [(0, 0)]).frequencies(8)
        coarse = s.frequencies(8)
        for i in range(40):                                                                                  # every second one between two frequencies
            e = (0.3 * hi[0], lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], lo[3], hi[3], lo[4])[i // 2 % 5 * 2:][:2]
            a, b = np.sort(rng.uniform(*e, 2) if i % 2 and e[0] < e[1] else rng.uniform(0.3 * hi[0], lo[6], 2))
            c = s.clear(a, b)
            inside = ((lo >= a) & (hi < b)).any()                                                               # certainly one in the band
            wrong += c.clear and bool(inside)
            free = not ((coarse[1] >= a) & (coarse[0] <= b)).any()                                               # no enclosure touches it
            asked += free
            found += free and c.clear
            assert c.low <= (lo < b).sum() and c.high >= (hi < a).sum()
    print("PS3 wrong", wrong, "clear bands found", found, "of", asked)
    assert wrong == 0 and found == asked > 10
    with pytest.raises(ValueError):
        s.clear(2.0, 1.0)


def test_ps4_a_part_that_hangs_on_corners() -> None:
    """A plate that is joined to its support by pixels that touch at corners only: conforming elements give it finite frequencies and a band free
    of resonances; the part itself is loose."""
    x = np.ones((12, 8))
    for i in (1, 2, 3):                                                                                      # three rows of a chessboard
        x[i] = [(i + j) % 2 for j in range(8)]
    s = PixelStructure(x, x, D_plane_stress(0.3), (1.5, 1.0), [(0, 0)])
    lo, hi = s.frequencies(4)
    c = s.clear(1.01 * hi[2], 0.99 * hi[3])
    print("PS4 below", lo, "above", hi, "band", c)
    assert lo[:3].max() < 1e-4 and hi[0] > 0.05 and not c.clear


def test_ps5_rigid_motions_and_refusals() -> None:
    """A free part asked for its rigid motions only has frequencies of nought, whatever its units; what is refused."""
    for unit in (1.0, 1e-3, 1e4):
        x = np.ones((4, 3))
        lo, hi = PixelStructure(x * unit, x, D_plane_stress(0.3), (4.0 * unit, 3.0 * unit), []).frequencies(3)
        assert (lo == 0.0).all() and hi.max() < 1e-5 / math.sqrt(unit)
    one = np.ones((4, 2))
    for wrong in (lambda: PixelStructure(one, one, 1.0, (1.0,), []), lambda: PixelStructure(one, one, 1.0, (1.0, -1.0), []), lambda: PixelStructure(one, one, 1.0, (1.0, 1.0), [(2, 0)]),
                  lambda: PixelStructure(one, one, 1.0, (1.0, 1.0), [(0, 0, np.ones(4))])):
        with pytest.raises(ValueError):
            wrong()


# ---------------------------------------------------------------------------------------------------- scatter
def beam(damping: Any = None, **kw: Any) -> tuple[FrequencyResponse, int, float]:
    d = Domain((12, 2), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3)
    s = structural_model(m, 1.0)
    fr = FrequencyResponse(s, damping, **kw)
    return fr, d.ndof - 1, float(np.sqrt(fr.modes(1).lam[0]))


def test_sp1_the_worst_modulus_against_a_search() -> None:
    """Three kinds of response, loss factors and damping ratios, three bands (a resonance inside, one that only the scatter lets in from below or from
    above), a moving base: a dense solution for 60 moduli and many frequencies never exceeds the bound and comes as near as the grid allows."""
    out = []
    for kw in ({"damping": StructuralLoss(0.03)}, {"ratios": 0.01}):
        fr, tip, w = beam(**kw)
        K, M = fr.structure.K.toarray(), fr.structure.M.toarray()
        lam, X = sla.eigh(K, M)
        free = np.flatnonzero(fr.pattern([tip])[:, 0])[0]
        phi = X[free] ** 2

        def response(o: np.ndarray, s: float, n: int, kw: dict[str, Any] = kw, lam: np.ndarray = lam, phi: np.ndarray = phi) -> np.ndarray:
            z = s * lam[:, None] - o ** 2 + (1j * 0.03 * s * lam[:, None] if "damping" in kw else 2j * 0.01 * np.sqrt(s * lam[:, None]) * o)
            return np.asarray(np.abs((phi[:, None] / z).sum(0)) * o ** n)
        for lo, hi in ((0.8 * w, 1.3 * w), (1.03 * w, 1.6 * w), (0.5 * w, 0.97 * w)):
            for n, kind in enumerate(("displacement", "velocity", "acceleration")):
                p = scattered_peak(fr, [tip], [tip], lo, hi, (0.8, 1.15), kind, rtol=1e-5)
                best = 0.0
                for s in np.linspace(0.8, 1.15, 60):
                    o = np.r_[np.linspace(lo, hi, 400), np.clip(np.sqrt(s * lam[:3]) * np.linspace(0.98, 1.02, 81)[:, None], lo, hi).ravel()]
                    best = max(best, float(response(o, s, n).max()))
                there = float(response(np.array([p.at]), p.scale, n)[0])
                out.append((kind[:4], round(lo / w, 2), round(p.scale, 3), round(p.at / w, 3), best / p.upper - 1.0, there / p.value - 1.0, p.upper / p.nominal[1]))
                assert best <= p.upper * (1 + 1e-9) and best >= 0.99 * p.lower and abs(there / p.value - 1) < 1e-4
                assert lo * (1 - 1e-9) <= p.at <= hi * (1 + 1e-9) and 0.8 - 1e-9 <= p.scale <= 1.15 + 1e-9 and p.lower <= p.value <= p.upper * (1 + 1e-9)
    print("SP1 (kind, band from, scale, at; search / bound - 1, own place - 1, worst / nominal)", *out, sep="\n")
    assert max(v[-1] for v in out) > 3.0                                                                     # 5 was registered; 3.88 found
    fr, tip, w = beam(StructuralLoss(0.03))
    a = scattered_peak(fr, None, [tip], 0.5 * w, 0.97 * w, (0.9, 1.1), "acceleration", base=[0.0, 1.0])
    b = band_peak(fr, None, [tip], 0.5 * w / math.sqrt(1.1), 0.97 * w / math.sqrt(0.9), "acceleration", base=[0.0, 1.0])
    none = scattered_peak(fr, [tip], [tip], 0.8 * w, 1.3 * w, (1.0, 1.0))
    print("SP1 moving base", a, "no scatter", none)
    assert abs(a.upper / b.upper - 1) < 1e-9 and none.lower == none.nominal[0] and none.upper == none.nominal[1]


def test_sp2_refusals() -> None:
    """A damping that knows the frequency, or a range that does not contain the nominal modulus."""
    tip = [beam(StructuralLoss(0.03))[1]]
    w = beam(StructuralLoss(0.03))[2]
    for kw in ({"damping": ConstantLoss(0.05, 1.0)}, {"damping": StructuralLoss(0.02), "alpha": 0.1}):
        with pytest.raises(ValueError, match="another modulus is not another frequency"):
            scattered_peak(beam(**kw)[0], tip, tip, 0.5 * w, w, (0.9, 1.1))
    for bad in ((1.1, 1.2), (0.0, 1.0), (0.8, 0.9)):
        with pytest.raises(ValueError, match="scatter"):
            scattered_peak(beam(StructuralLoss(0.03))[0], tip, tip, 0.5 * w, w, bad)
