"""Laminated shells with moderately large rotations (docs/foundations/prereg/SD7a_nonlinear_shell.md)."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import trapezoid
from scipy.optimize import brentq
from test_laminate_study import CFRP, held

from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh, flat_rectangle, parametric_surface
from toporlogy.fem.shell_nonlinear import NonlinearShell, imperfect
from toporlogy.solvers.imperfection import southwell

E, NU, T = 1e5, 0.316, 1.0
D, A = E * T ** 3 / 12 / (1 - NU ** 2), E * T / (1 - NU ** 2)


def strip(mesh: ShellMesh) -> LaminatedShell:
    """Pinned, immovable ends; no strain across."""
    fix = held(mesh, {"left": (0, 2), "right": (0, 2)}) + [6 * k + c for k in range(mesh.nn) for c in (1, 3, 5)]
    return LaminatedShell(mesh, LaminateSection.isotropic(E, NU, T), sorted(set(fix)))


def test_ns1_tangent_and_small_loads() -> None:
    mesh = parametric_surface(lambda s, t: (100 * s, 60 * t, 12 * np.sin(np.pi * s)), 5, 4)
    sh = LaminatedShell(mesh, LaminateSection(Laminate.from_angles(CFRP.stiffness, [30, -20, 90], 0.3)),
                        held(mesh, {"left": tuple(range(6))}))
    nl = NonlinearShell(sh, sh.pressure_load(1.0))
    rng = np.random.default_rng(0)
    x, v = rng.normal(size=(2, len(sh.free))) * 0.5
    Kv = nl.linearize(x).matrix @ v
    err = np.abs((nl.linearize(x + 1e-6 * v).residual - nl.linearize(x - 1e-6 * v).residual) / 2e-6 - Kv).max() / np.abs(Kv).max()
    small = nl.load_steps([1e-6])[0].u
    linear = 1e-6 * np.asarray(sh.solve(1.0, sh.pressure_load(1.0))).ravel()
    print("NS1 tangent", err, "small load against the linear shell", np.abs(small - linear).max() / np.abs(linear).max())
    assert err <= 1e-8 and np.abs(small - linear).max() <= 1e-4 * np.abs(linear).max()


def test_ns2_strip_with_fixed_ends_under_pressure() -> None:
    """Cylindrical bending with a membrane force: closed form."""
    L, q = 200.0, 0.02

    def w(x: np.ndarray, S: float) -> np.ndarray:
        k = np.sqrt(S / D)
        return q / S * (x * (L - x) / 2 - (1 - np.cosh(k * (x - L / 2)) / np.cosh(k * L / 2)) / k ** 2)
    xs = np.linspace(0, L, 20001)
    S = brentq(lambda s: float(trapezoid(np.gradient(w(xs, s), xs, edge_order=2) ** 2, xs)) / 2 / L * A - s, 1e-3, 1e4)
    out = []
    for n in (10, 20, 40):
        sh = strip(flat_rectangle(L, 10.0, n, 1))
        nl = NonlinearShell(sh, sh.pressure_load(q))
        p = nl.load_steps([0.1, 0.3, 1.0])[-1]
        out.append((abs(float(np.abs(p.u[2::6]).max() / w(np.array(L / 2), S)) - 1), abs(float(nl.resultants(p.u)[..., 0].mean()) / S - 1)))
    order = np.log2(np.array(out[1]) / np.array(out[2]))
    print("NS2 deflection and force", out, "orders", order, "deflection over thickness", float(w(np.array(L / 2), S)))
    assert max(out[2]) <= 1e-3 and order.min() >= 1.5


def test_ns3_clamped_square_plate() -> None:
    """Levy's deflections of the centre, ν = 0.316; the numbers are quoted from memory."""
    a, ref = 200.0, {17.79: 0.237, 38.3: 0.471, 63.4: 0.695, 95.0: 0.912, 134.9: 1.121, 184.0: 1.323, 245.0: 1.521, 318.0: 1.714,
                     402.0: 1.902}
    mesh = flat_rectangle(a / 2, a / 2, 16, 16)
    fix = held(mesh, {"right": tuple(range(6)), "top": tuple(range(6)), "left": (0, 4), "bottom": (1, 3)})
    sh = LaminatedShell(mesh, LaminateSection.isotropic(E, NU, T), fix)
    nl = NonlinearShell(sh, sh.pressure_load(E * T ** 4 / a ** 4))
    err = [abs(p.u[2]) / T / r - 1 for p, r in zip(nl.load_steps(list(ref)), ref.values(), strict=True)]
    print("NS3", np.round(err, 4))
    assert np.abs(err).max() <= 0.03


def test_ns4_southwell_finds_the_bifurcation_of_a_sandwich() -> None:
    core = ElasticTensor.orthotropic(1.0, 1.0, 1000.0, 1.0, 300.0, 150.0, 0.0, 0.0, 0.0)
    faces = [Ply(CFRP.stiffness, a, 0.125) for a in (45, -45, 0, 90)]
    lam = Laminate((*faces, Ply(core, 0.0, 6.0), *faces[::-1]))
    mesh = flat_rectangle(600.0, 400.0, 18, 12)

    def shell(m: ShellMesh) -> LaminatedShell:
        fix = held(m, {"left": (2, 3), "right": (2, 3), "bottom": (2, 4), "top": (2, 4)}) + [0, 1, 6 * 18 + 1]
        return LaminatedShell(m, LaminateSection(lam), sorted(set(fix)))
    sh = shell(mesh)
    F = sh.line_load(mesh.node_sets["left"], (1000.0, 0, 0)) + sh.line_load(mesh.node_sets["right"], (-1000.0, 0, 0))
    lamc, phi = sh.buckling(F, 2)
    bent = shell(imperfect(mesh, phi[:, 0], 0.01))
    dof = 6 * int(np.abs(phi[2::6, 0]).argmax()) + 2
    P = np.linspace(0.3, 0.9, 13) * lamc[0]
    d = np.array([abs(p.u[dof]) for p in NonlinearShell(bent, F).load_steps(P)])
    fit = southwell(P, d, (P[0], P[-1]))
    found, size = fit.lam_cr, fit.amplitude
    print("NS4 linear", lamc, "Southwell", found, "ratio", found / lamc[0] - 1, "imperfection", size, "largest deflection", d.max())
    assert abs(found / lamc[0] - 1) <= 0.01 and abs(size / 0.01 - 1) <= 0.1


def test_ns5_a_shallow_arch_snaps_through() -> None:
    """w₀ = h₀ sin(πx/L), load q sin(πx/L): q(a) = (π/L)⁴ [D (a − h₀) + A/4 (a² − h₀²) a] for the amplitude a."""
    L, h0, n = 200.0, 4.0, 40
    mesh = parametric_surface(lambda s, t: (L * s, 10 * t, h0 * np.sin(np.pi * s)), n, 1)
    sh = strip(mesh)
    x = mesh.nodes[mesh.facets].mean(axis=1)[:, 0]
    p = np.sin(np.pi * x / L)
    nl = NonlinearShell(sh, sh.surface_load(np.stack([0 * p, 0 * p, -p], 1)))
    mid = int(np.argmin(np.linalg.norm(mesh.nodes[:, :2] - [L / 2, 0.0], axis=1)))
    pts = nl.path(4.0, lambda q: q.u[6 * mid + 2] < -2.2 * h0, max_steps=400, largest=6.0)
    a = np.array([h0 + q.u[6 * mid + 2] for q in pts])
    got = np.array([q.factor for q in pts])
    ref = -(np.pi / L) ** 4 * (D * (a - h0) + A / 4 * (a ** 2 - h0 ** 2) * a)
    top = ref.max()
    turns = int((np.diff(np.sign(np.diff(got))) != 0).sum())
    print("NS5 points", len(pts), "largest error over the limit load", np.abs(got - ref).max() / top, "limit", got.max() / top - 1,
          "turning points", turns, "rotation", max(q.rotation for q in pts))
    assert turns >= 2 and np.abs(got - ref).max() <= 0.02 * top and a.min() <= -h0


def test_ns6_refusals() -> None:
    sh = strip(flat_rectangle(10.0, 5.0, 2, 1))
    with pytest.raises(ValueError, match="no component"):
        NonlinearShell(sh, np.zeros(sh.ndof))
    with pytest.raises(ValueError, match="is held"):
        NonlinearShell(sh, sh.pressure_load(1.0)).along(0, [0.1])
    with pytest.raises(ValueError, match="does not move"):
        imperfect(sh.mesh, np.zeros(sh.ndof), 1.0)
    with pytest.raises(RuntimeError, match="no equilibrium"):
        NonlinearShell(sh, sh.pressure_load(1e4)).load_steps([1.0], max_iter=2)
