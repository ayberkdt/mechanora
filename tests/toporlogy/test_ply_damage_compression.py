"""Progressive damage of laminates in compression (docs/foundations/prereg/FD_L03_compression.md)."""
from __future__ import annotations

import functools
from typing import Any

import numpy as np
import pytest

from test_ply_damage import EL, INNER, MEASURED, OUTER, TOUGH, UD, WISNOM
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.ply_damage import LaminateDamage, matrix_friction
from toporlogy.core.validity import ValidityWarning
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.laminate_damage import NotchedLaminate, band_widths, laminate_strength, transfer_length
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.optimization.measured_data import read_measured

PLY = 0.125
DATA = MEASURED / "im7_8552_open_hole_compression_lee_2008"


# ------------------------------------------------------------------------------------------------- HC1
def test_hc1_a_ply_alone() -> None:
    """Pressed along the fibres and across them, a ply has its own strengths."""
    law = LaminateDamage(EL, UD, TOUGH, [(0.0, 1.0)], 0.5, friction=matrix_friction(UD))
    along, e1 = laminate_strength(law, 0.0, 800, 1.3 * 1200.1 / EL.E1, compression=True)
    across, e2 = laminate_strength(law, 90.0, 800, 1.3 * 199.8 / EL.E2, compression=True)
    print("HC1", along, across, e1 * EL.E1, e2 * EL.E2)
    assert abs(along / 1200.1 - 1) <= 0.005 and abs(across / 199.8 - 1) <= 0.005
    assert abs(e1 * EL.E1 / 1200.1 - 1) <= 0.005 and e1 > 0
    assert transfer_length(UD, PLY, True) == pytest.approx(1200.1 * PLY / (2 * 92.3), rel=1e-14)


# ------------------------------------------------------------------------------------------------- HC2
def test_hc2_a_bar_that_kinks() -> None:
    """20 mm of fibres pressed together, one row of cells 1 % weaker: through the snap-back, energy and closed form."""
    X, G, out = 0.99 * 1200.1, TOUGH.fibre_compression, []
    for cells in (5, 11, 21):
        mesh = rectangle(cells, 1, 20.0, 1.0)
        q = np.ones(4 * cells)
        q[4 * (cells // 2):4 * (cells // 2) + 4] = 0.99
        law = LaminateDamage(EL, UD, TOUGH, [(0.0, 1.0)], band_widths(mesh, [0.0]), wide="weaken", quality=q, viscosity=1e-3,
                             friction=matrix_friction(UD))
        hp = HistoryProblem(mesh, law, 1.0, "stress", on_outside="ignore")
        x, h = mesh.points, 20.0 / cells
        right = np.flatnonzero(x[:, 0] > 20.0 - 1e-9)
        load, c = np.zeros(hp.ndof), np.zeros(hp.ndof)
        load[2 * right] = -0.5 * 1200.1
        k = np.flatnonzero(np.abs(x[:, 1]) < 1e-9)
        k = k[np.argsort(x[k, 0])]
        c[2 * k[cells // 2 + 1]], c[2 * k[cells // 2]] = -1.0, 1.0                           # shortening of the weak cell
        A = 2 * h * X ** 2 / (2 * EL.E1 * G - h * X ** 2)
        r = np.concatenate([[0.5, 1.0], 1.0 + np.linspace(0, 0.05, 11)[1:], 1.05 + np.linspace(0, 14.0, 240)[1:] / A])
        rows: list[tuple[float, float]] = []
        path = hp.follow(load, c, r * X / EL.E1 * h, np.concatenate([2 * np.flatnonzero(x[:, 0] < 1e-9), [1]]),
                         watch=lambda u, lam, res, rows=rows, right=right: rows.append((lam * 1200.1, -float(u[2 * right[0]]))))
        assert path.ok and not path.jumps
        s = X * np.where(r > 1, np.exp(A * (1 - np.maximum(r, 1.0))), r)
        u, got = s / EL.E1 * (20.0 - h) + r * X / EL.E1 * h, np.array(rows)
        spent = float(np.einsum("n,nka->", hp.dV.reshape(-1), hp.store.committed["dissipated"])) / G
        out.append((np.abs(got[:, 0] - s).max() / X, np.abs(got[:, 1] - u).max() / u.max(), spent))
    print("HC2 stress, end displacement, energy over G", out)
    assert max(max(a, b) for a, b, _ in out) <= 2e-3 and max(abs(v - 1) for *_, v in out) <= 0.01


# ------------------------------------------------------------------------------------------------- HC3 to HC6
@functools.cache
def _pressed(d: float, first: float = 0.2, factor: float = 1.0, length: float = 6.0, Xc: float = 1200.1) -> Any:
    def ply(s: OrthotropicStrength) -> OrthotropicStrength:
        return OrthotropicStrength(s.Xt, Xc, s.Yt, s.Yc, s.S12, S23=s.S23)
    H = factor * transfer_length(ply(UD), PLY, True)
    m = NotchedLaminate(d, 5.0 * d, length * d, [(a, f) for a, f, _ in WISNOM], EL, [ply(s) for *_, s in WISNOM], TOUGH, H, first,
                        20, compression=True, spacing=PLY, wide="weaken", friction=matrix_friction(UD))
    r = m.run(np.r_[np.arange(1, 9) * 0.0005, 0.004 + np.arange(1, 400) * 0.001])
    print(f"hole {d:g} mm, band {H:.2f}, cells {first:g}, length {length:g} d, Xc {Xc:g}: {r.strength:.1f} MPa, passed {r.ok} "
          f"{r.reason}, kinked {r.crack:.2f} mm, {len(r.stress)} points, jumps {len(r.jumps)}, spent {np.round(r.dissipated[-1], 3)}")
    return r


def test_hc3_the_mesh_along_the_ligament_and_the_length() -> None:
    a, b, c = _pressed(6.4, 0.4), _pressed(6.4), _pressed(6.4, 0.4, length=12.0)
    print("HC3", a.strength, b.strength, c.strength, "measured 351")
    assert a.ok and b.ok and c.ok
    assert abs(a.strength / b.strength - 1) <= 0.03 and abs(c.strength / a.strength - 1) <= 0.03


def test_hc4_the_height_of_the_band() -> None:
    r = {k: _pressed(6.4, factor=k).strength for k in (0.5, 1.0, 2.0)}
    print("HC4", r)
    assert max(abs(r[k] / r[1.0] - 1) for k in (0.5, 2.0)) <= 0.05


def test_hc5_the_laminate_without_a_hole() -> None:
    """Measured 675 MPa. Nothing but the plies goes in."""
    H, rows = transfer_length(UD, PLY, True), WISNOM
    law = LaminateDamage(EL, [s for *_, s in rows], TOUGH, [(a, f) for a, f, _ in rows],
                         band_widths(rectangle(1, 1, H, H), [a for a, *_ in rows], (1.0, 0.0), points=1), spacing=PLY,
                         friction=matrix_friction(UD))
    s, e = laminate_strength(law, compression=True)
    print("HC5 strength", s, "strain", e, "measured 675")
    assert abs(s / 675.0 - 1) <= 0.10


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore:the crack band")
def test_hc6_four_holes() -> None:
    data, out = read_measured(DATA), {}
    for d, s in zip(data.column("diameter") * 1e3, data.column("strength") / 1e6, strict=True):
        if d > 0:
            r = _pressed(float(d))
            assert r.ok
            out[float(d)] = r.strength / float(s) - 1
    print("HC6", out)
    assert len(out) == 4 and max(abs(v) for v in out.values()) <= 0.10


# ------------------------------------------------------------------------------------------------- HC7
def test_hc7_what_the_result_says() -> None:
    """Magnitudes; the ligament kinks and does not tear; the same strip in tension is another one."""
    r = _pressed(6.4, 0.4)
    assert (r.stress[1:] > 0).all() and (np.diff(r.opening) > 0).all() and r.end[1] > 0
    first = r.damage["fibre_compression"].max(), r.damage["fibre_tension"].max()
    print("HC7 damage", first, "spent", r.dissipated[-1], "kinked", r.crack)
    assert first[0] > 0.5 and first[1] == 0.0 and r.dissipated[-1][0] == 0.0 and r.dissipated[-1][1] > 0.0
    with pytest.warns(ValidityWarning, match="higher than half the hole"):
        NotchedLaminate(1.5, 7.5, 9.0, [(0.0, 0.5), (90.0, 0.5)], EL, [INNER, INNER], TOUGH, 0.81, 0.2, 20, compression=True)
    assert OUTER.Xc == UD.Xc
