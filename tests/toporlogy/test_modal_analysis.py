"""Modal analysis with a proof (docs/foundations/prereg/DY8_modal_analysis.md)."""
from __future__ import annotations

import json
from dataclasses import replace
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla

from toporlogy.configuration.build import build_setup
from toporlogy.core.domain import Domain
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.mass_properties import MassDistribution
from toporlogy.fem.body_motion import rigid_motions
from toporlogy.fem.buckling import LinearBuckling
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import (carried_mass, ground_springs, lumped_mass, modal_analysis, structural_model)
from toporlogy.fem.shell import cylinder_surface, flat_rectangle
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity

BETA = np.array([1.875104068711961, 4.694091132974174, 7.854757438237613])                                    # clamped and free beam


def cantilever(shape: tuple[int, ...], h: float, element: str = "Q4IM", nu: float = 0.0) -> Modal:
    d = Domain(shape, h=h)
    return Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=nu, element=element)


def test_da1_rod_with_both_masses() -> None:
    """Axial modes of a clamped rod of linear elements in closed form, with the consistent and the lumped mass: above and
    below the exact values, and their mean is of fourth order."""
    n, h = 16, 0.5
    m = cantilever((n, 2), h, "Q4")
    one, L = np.ones(m.n_elements), n * h
    kh = (2 * np.arange(1, 4) - 1) * np.pi / 2 / n
    want = {"consistent": 6 / h ** 2 * (1 - np.cos(kh)) / (2 + np.cos(kh)), "lumped": 2 / h ** 2 * (1 - np.cos(kh))}
    K, err = m.stiffness(one).toarray(), {}
    for name, M in (("consistent", m.mass_matrix(one)), ("lumped", lumped_mass(m, one))):
        lam = sla.eigh(K, M.toarray(), eigvals_only=True)
        err[name] = float(max(np.abs(lam / v - 1).min() for v in want[name]))
    exact = (kh / h) ** 2
    e = {k: v / exact - 1 for k, v in want.items()}
    mean = 0.5 * (np.sqrt(want["consistent"]) + np.sqrt(want["lumped"])) / np.sqrt(exact) - 1
    print("DA1", err, "over exact", e, "mean of the frequencies", mean, "mass", float(lumped_mass(m, one).sum()) / 2)
    assert max(err.values()) <= 1e-11 and (e["consistent"] > 0).all() and (e["lumped"] < 0).all() and np.abs(mean[0]) <= 1e-2 * e["consistent"][0]
    full = structural_model(m)
    assert abs(L * 1.0 - full.whole.matvec(np.tile([1.0, 0], m.domain.nn))[::2].sum()) <= 1e-12


def test_da2_masses_in_every_direction() -> None:
    """All modes and the supports carry the whole mass in every direction; a slender cantilever against the beam: transverse
    share 4 terms, axial share 8/π², moment of inertia about the root 12/β⁴."""
    d = Domain((4, 3, 2), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)))
    s = structural_model(m, 1.0, np.random.default_rng(1).uniform(0.3, 1, d.ne))
    lam, phi = sla.eigh(s.K.toarray(), s.M.toarray())
    r = modal_analysis(s, 6)
    full = np.zeros((s.ndof, lam.size))
    full[s.free] = phi
    every = ((full.T @ r.body.MR) ** 2).sum(0)
    e0 = float(np.abs((every + r.held) / r.total - 1).max())
    m = cantilever((100, 4), 0.25)
    r = modal_analysis(structural_model(m), 12)
    L = 25.0
    gamma = r.participation
    root = gamma[:, 2] + r.body.centre[0] * gamma[:, 1]                                    # rotation about the root
    f1 = BETA[0] ** 2 / L ** 2 * np.sqrt(1 / 12) / (2 * np.pi)
    trans = r.effective[:, 1] / r.total[1]
    axial = r.effective[:, 0] / r.total[0]
    big = np.argsort(-trans)[:3]
    J0 = L ** 3 / 3
    got = {"transverse": trans[np.sort(big)], "axial": axial.max(), "root": root[0] ** 2 / J0, "f1": r.frequency[0] / f1 - 1}
    print("DA2 everything", e0, got, "modes for 90 %", r.modes_for(0.9), "held", r.held / r.total)
    assert e0 <= 1e-11 and np.abs(got["transverse"] - [0.6131, 0.1883, 0.0647]).max() <= 1.5e-3
    assert abs(got["axial"] - 8 / np.pi ** 2) <= 1e-3 and abs(got["root"] - 12 / BETA[0] ** 4) <= 2e-3 and abs(got["f1"]) <= 5e-3


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6"])
def test_da3_nafems_fv32(element: str) -> None:
    """Tapered membrane of the NAFEMS benchmark FV32: six frequencies."""
    n = (32, 16) if element == "Q4" else (16, 8)
    q = rectangle(*n, 10.0, 1.0, element)
    X = q.points.copy()
    X[:, 1] = (X[:, 1] - 0.5) * (5.0 - 0.4 * X[:, 0])
    mesh = Mesh(X, q.cells, element)
    m = MeshModal(MeshElasticity(MeshDomain(mesh), D_plane_stress(0.3), (2 * np.flatnonzero(X[:, 0] < 1e-9)[:, None] + [0, 1]).ravel(), 0.05))
    r = modal_analysis(structural_model(m, 200e9, 8000.0), 6)
    want = np.array([44.623, 130.03, 162.70, 246.05, 379.90, 391.44])
    e = r.frequency[:6] / want - 1
    print("DA3", element, r.frequency[:6], e, "proved below", np.sqrt(r.below) / 2 / np.pi, "widest bound", float((r.upper / r.lower - 1).max()))
    assert np.abs(e).max() <= (0.012 if element == "Q4" else 1e-3) and (r.upper / r.lower - 1).max() <= 1e-9


def test_da4_preload_up_to_buckling_and_beyond() -> None:
    """Beam on two hinges under an axial force: λ₁ falls in proportion to the force and vanishes at the load factor that the
    buckling solver finds; beyond it the negative eigenvalues count the buckled modes; tension stiffens."""
    d = Domain((80, 4), h=0.25)
    X = np.asarray(d.node_coords())
    mid = np.abs(X[:, 1] - 0.5) < 1e-9
    a, b = (int(np.flatnonzero(mid & (np.abs(X[:, 0] - v) < 1e-9))[0]) for v in (0.0, 20.0))
    fixed = [2 * a, 2 * a + 1, 2 * b + 1]
    m = Modal(d, fixed, nu=0.0, element="Q4IM")
    st = Elasticity(d, fixed, nu=0.0, element="Q4IM")
    E = np.ones(d.ne)
    F = np.zeros(d.ndof)
    for x, sg in ((0.0, 1.0), (20.0, -1.0)):
        on = np.flatnonzero(np.abs(X[:, 0] - x) < 1e-9)
        w = np.where((X[on, 1] < 1e-9) | (X[on, 1] > 1 - 1e-9), 0.5, 1.0)
        F[2 * on] = sg * 1e-3 * w / w.sum()
    u = st.solve_numpy(E, F)[:, 0]
    B = LinearBuckling(st)
    mu, _ = B.modes(E, E, u, 3)
    crit = 1.0 / mu
    KG, s = B.geometric_matrix(E, u), structural_model(m)
    lam0 = modal_analysis(s, 2).eigenvalue[0]
    rows, counts = [], []
    for f in (-1.0, 0.25, 0.5, 0.9, 1.0 - 1e-6, 1.0 + 1e-6, 1.5, 0.5 * (crit[1] + crit[2]) / crit[0]):
        r = modal_analysis(replace(s, K=(s.K + f * crit[0] * KG).tocsr()), 4)
        rows.append(float(r.eigenvalue[0] / lam0 - (1 - f)))
        counts.append((r.negative, int((crit < f * crit[0]).sum())))
    euler = crit[0] * 1e-3 / (np.pi ** 2 / 12 / 400)
    print("DA4 critical force over Euler", euler, "λ₁/λ₀ − (1 − P/P_c)", rows, "negative against buckled", counts)
    assert abs(euler - 1) <= 0.02 and np.abs(rows[:7]).max() <= 3e-3 and all(a_ == b_ for a_, b_ in counts)


def test_da5_object_on_a_beam() -> None:
    """A body with mass, offset and rotary inertia on the end of a massless beam: two frequencies from the flexibility of the
    beam; the mass matrix gives the energy of every rigid motion; as a point the offset is lost."""
    m = cantilever((80, 4), 0.25)
    X = np.asarray(m.domain.node_coords(), float)
    L, EI, GA = 20.0, 1 / 12, 0.5 * 5 / 6
    tip = np.flatnonzero(np.abs(X[:, 0] - L) < 1e-9)
    body = MassDistribution.from_inertia(2.0, [L + 1.5, 0.5, 0.0], np.diag([1.0, 1.0, 3.0]))
    A = carried_mass(X, tip, body)
    r = modal_analysis(structural_model(m, 1.0, 1e-9).plus(M=A), 2)
    C = np.array([[L ** 3 / 3 / EI + L / GA, L ** 2 / 2 / EI], [L ** 2 / 2 / EI, L / EI]])                      # flexibility at the end
    e = 1.5
    Mt = np.array([[2.0, 2.0 * e], [2.0 * e, 3.0 + 2.0 * e * e]])
    want = 1.0 / np.sort(np.linalg.eigvals(C @ Mt).real)[::-1]
    R = rigid_motions(X, body.centre[:2])
    energy = float(np.abs(R.T @ (A @ R) - np.diag([2.0, 2.0, 3.0])).max())
    d3 = Domain((3, 2, 2), h=1.0)
    X3 = np.asarray(d3.node_coords(), float)
    B = np.random.default_rng(3).normal(size=(3, 3))
    b3 = MassDistribution.from_inertia(1.7, [4.0, 2.0, -1.0], np.trace(B @ B.T) * np.eye(3) - B @ B.T)
    A3 = carried_mass(X3, np.flatnonzero(X3[:, 0] == 3), b3)
    R3 = rigid_motions(X3, b3.centre)
    w3 = np.zeros((6, 6))
    w3[:3, :3], w3[3:, 3:] = 1.7 * np.eye(3), b3.inertia
    energy3 = float(np.abs(R3.T @ (A3 @ R3) - w3).max())
    point = modal_analysis(structural_model(m, 1.0, 1e-9).plus(M=carried_mass(X, tip, MassDistribution.from_inertia(2.0, [L, 0.5, 0], np.eye(3) * 1e-6))), 1)
    print("DA5 frequencies", np.sqrt(r.eigenvalue[:2] / want) - 1, "energy", energy, energy3, "as a point", point.eigenvalue[0] / want[0] - 1)
    assert np.abs(np.sqrt(r.eigenvalue[:2] / want) - 1).max() <= 5e-3 and max(energy, energy3) <= 1e-12 and point.eigenvalue[0] / want[0] - 1 >= 0.05
    d1 = Domain((3, 3), h=1.0)
    s = structural_model(Modal(d1, [], sigma=-1.0), 1e6, 1.0)
    k = modal_analysis(s.plus(K=ground_springs(s.ndof, np.arange(s.ndof), 0.5 / d1.nn)), 3)                                      # a stiff body on springs
    print("DA5 springs", k.eigenvalue)
    assert np.abs(k.eigenvalue[:2] / (0.5 / 9.0) - 1).max() <= 1e-3


def test_da6_how_much_takes_part() -> None:
    """A free body moves as a whole; a thin strip on a heavy block vibrates alone."""
    d = Domain((24, 16), h=1.0, frac=np.array([[float(i < 12 or 6 <= j < 7) for j in range(16)] for i in range(24)]))
    m = Modal(d, [], sigma=-1e-4)
    r = modal_analysis(structural_model(m), 6)
    strip = 12.0 / (12 * 16 + 12)
    print("DA6 share that takes part", r.share, "strip", strip, "λ", r.eigenvalue[:4], "held", r.held)
    assert np.abs(r.eigenvalue[:3]).max() <= 1e-9 * r.eigenvalue[3] and r.share[3] <= 1.5 * strip and r.share[:3].max() <= 1 + 1e-12
    whole = np.zeros((r.modes.shape[0], 1))
    whole[::2] = 1.0
    assert r.share[:3].min() >= 0.3 and np.abs(r.held).max() <= 1e-9 * r.total.max()


def test_da7_shells() -> None:
    """A square plate of isotropic layers on simple supports: Navier's frequencies with their double ones; a short cylinder:
    every mode with waves around it is double."""
    a, t = 1.0, 0.01
    plate = flat_rectangle(a, a, 28, 28)
    P = plate.nodes
    rim = np.flatnonzero((np.abs(P[:, :2]) < 1e-9).any(1) | (np.abs(P[:, :2] - a) < 1e-9).any(1))
    s = LaminatedShell(plate, LaminateSection.isotropic(70e9, 0.3, t, rho=2700.0), np.unique(np.r_[6 * rim, 6 * rim + 1, 6 * rim + 2]))
    r = modal_analysis(structural_model(s), 6)
    D = 70e9 * t ** 3 / 12 / (1 - 0.09)
    mn = np.array([2, 5, 5, 8, 10, 10])
    want = np.pi / 2 * mn * np.sqrt(D / 2700.0 / t) / a ** 2
    e = r.frequency[:6] / want - 1
    c = cylinder_surface(0.5, 1.0, 40, 12)
    ends = np.flatnonzero((np.abs(c.nodes[:, 2] - c.nodes[:, 2].min()) < 1e-9) | (np.abs(c.nodes[:, 2] - c.nodes[:, 2].max()) < 1e-9))
    q = modal_analysis(structural_model(LaminatedShell(c, LaminateSection.isotropic(70e9, 0.3, 0.005, rho=2700.0), (6 * ends[:, None] + np.arange(6)).ravel())), 8)
    print("DA7 plate", e, [len(g) for g in r.groups], "cylinder", q.frequency, [len(g) for g in q.groups], "share", r.cumulative[-1])
    assert np.abs(e).max() <= 0.02 and [len(g) for g in r.groups][:3] == [1, 2, 1] and sum(len(g) == 2 for g in q.groups) >= 3


def test_da8_from_a_file(tmp_path: Any) -> None:
    cfg = {"domain": {"type": "box", "shape": [24, 12]}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0},
           "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
           "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": [-1e-3, 0.0]}]}],
           "chain": [{"type": "density_filter", "rmin": 1.5}, {"type": "heaviside_projection", "beta": 8}], "objective": "compliance",
           "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 8},
           "post": [{"type": "modal_report", "n_modes": 5}, {"type": "modal_report", "n_modes": 5, "preload": 1.0}]}
    setup = build_setup(cfg)
    res = setup.study.run(max_iter=8)
    out = [step(res, setup.study, tmp_path) for _, step in setup.post]
    rec = json.loads((tmp_path / "modal_report.json").read_text(encoding="utf-8"))
    print("DA8", out[0]["summary"], "|", out[1]["summary"])
    assert len(out[0]["modes"]) >= 5 and rec["modes"][0]["frequency"] < out[0]["modes"][0]["frequency"]
    lo, hi = out[0]["modes"][0]["frequency_bounds"]
    assert lo <= out[0]["modes"][0]["frequency"] <= hi and out[0]["directions"] == ["x", "y", "rz"]


def test_da9_refusals() -> None:
    m = cantilever((4, 2), 1.0)
    X = np.asarray(m.domain.node_coords(), float)
    body = MassDistribution.from_inertia(1.0, [0, 0, 0], np.eye(3))
    with pytest.raises(ValueError, match="nodes that hold it"):
        carried_mass(X, [3], body)
    with pytest.raises(ValueError, match="stiffness >= 0"):
        ground_springs(4, [0], -1.0)
    with pytest.raises(ValueError, match="k must lie"):
        modal_analysis(structural_model(m), 10_000)
