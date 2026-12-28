"""Local failure of sandwich faces and cores (docs/foundations/prereg/SD5_sandwich.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.optimize import minimize
from test_laminate_study import CFRP, _differences, _study, held

from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_elasticity import bifurcation_factor, first_order_bending
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.sandwich import (CoreData, Face, SandwichSection, core_support, crimping_index, dimpling_index,
                                     wrinkling_index)
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import LaminateModel, LayUp, DesignLayer, PlyMaterial, laminate_study
from toporlogy.optimization.laminate_responses import BucklingRatio, InterlaminarIndex, LaminateMass
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.sandwich_responses import SANDWICH_MODES, SandwichIndex, sandwich_constraints
from toporlogy.optimizers.gcmma import GCMMA

iso = ElasticTensor.isotropic
EF = 70e3


def honeycomb(Ez: float, Gx: float, Gy: float, plane: float = 1e-3) -> ElasticTensor:
    """Hardly any stiffness in its plane (``plane`` × Ez). Round numbers, no data."""
    e = Ez * plane
    return ElasticTensor.orthotropic(e, e, Ez, e, Gx, Gy, 0.0, 0.0, 0.0)


def sandwich(tf: float, core: ElasticTensor, tc: float, nu: float = 0.3, angle: float = 0.0) -> SandwichSection:
    return SandwichSection(Laminate((Ply(iso(EF, nu), 0.0, tf), Ply(core, angle, tc), Ply(iso(EF, nu), 0.0, tf))), 1)


BOTH = np.array([[-1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])
CORES = {"honeycomb": (honeycomb(1000.0, 400.0, 200.0), 20.0, 0.5), "weak honeycomb": (honeycomb(300.0, 100.0, 60.0), 20.0, 0.5),
         "foam": (iso(100.0, 0.3), 20.0, 0.5), "foam, thick faces": (iso(100.0, 0.3), 20.0, 1.0),
         "weak foam": (iso(30.0, 0.3), 40.0, 1.0)}
LOADS = {"compression": BOTH, "bending": np.array([[-1.0, 0, 0], [1.0, 0, 0]]),
         "one face": np.array([[-1.0, 0, 0], [0.0, 0, 0]]), "shear": np.array([[0, 0, 1.0], [0, 0, 1.0]])}


# ------------------------------------------------------------------------------------------------- SW1, SW2 limits
def test_sw1_support_of_the_core_in_its_limits() -> None:
    h = core_support(honeycomb(1000.0, 400.0, 200.0, 1e-6))
    a = h.terms(np.array([0.1, 1.0, 5.0]), 0.0)
    against = np.abs((a[0] - a[1]) / 2000.0 - 1).max()                                      # 2 E_c / t_c
    together = [float(h.terms(0.1, th)[:2].sum()) / (0.5 * G * 0.01) - 1 for th, G in ((0.0, 400.0), (np.pi / 2, 200.0))]
    s = core_support(iso(100.0, 0.3)).terms(40.0, 0.7)
    half = float(s[0]) / 40.0 / (200.0 * 0.7 / (1.3 * 1.8)) - 1
    print("SW1", against, together, half, "opposite face", s[1] / s[0])
    assert against <= 1e-4 and np.abs(together).max() <= 1e-3 and abs(half) <= 1e-5 and abs(s[1] / s[0]) <= 1e-12


def test_sw2_formulas_of_the_handbooks() -> None:
    tf, D = 0.5, EF * 0.5 ** 3 / 12 * np.diag([1.0, 1.0, 0.5])
    flat = [Face(D, np.zeros((3, 3)), 1e12 * np.eye(2), 0.0)] * 2                      # thin faces, held at their middle
    r = wrinkling_index(flat, BOTH, honeycomb(1000.0, 400.0, 200.0, 1e-6), 20.0)
    thin = float(1 / r.index) / tf / (np.sqrt(2 / 3) * np.sqrt(EF * 1000.0 * tf / 20.0)) - 1
    r = wrinkling_index(flat, BOTH, iso(100.0, 0.0), 100.0)
    solid = float(1 / r.index) / tf / (0.5 * 4 ** (1 / 3) * (EF * 100.0 * 50.0) ** (1 / 3)) - 1
    print("SW2", thin, solid)
    assert abs(thin) <= 1e-3 and abs(solid) <= 1e-4


# ------------------------------------------------------------------------------------------------- SW3, SW4 three dimensions
def _exact(s: SandwichSection, N: np.ndarray, theta: float, wavelength: float) -> float:
    """Lowest exact load factor near the given wave, every ply with the stress of its face."""
    lam, c = s.laminate, s.core
    stress = np.zeros((len(lam.plies), 3))
    for part, n in ((slice(0, c), N[0]), (slice(c + 1, None), N[1])):
        A = (lam.Qbar[part] * lam.thicknesses[part, None, None]).sum(0)
        stress[part] = lam.Qbar[part] @ np.linalg.solve(A, n)

    def f(v: np.ndarray) -> float:
        k = 2 * np.pi / (wavelength * np.exp(v[0]))
        return bifurcation_factor(lam, stress, k * np.cos(theta + v[1]), k * np.sin(theta + v[1]), tol=1e-7)
    r = minimize(f, [0.0, 0.0], method="Nelder-Mead", bounds=[(-1.0, 1.0), (-0.5, 0.5)],
                 options={"initial_simplex": [[-0.1, -0.05], [0.1, 0.0], [0.0, 0.1]], "xatol": 1e-2, "fatol": 1e-5})
    return float(r.fun)


@pytest.mark.parametrize("core", CORES)
def test_sw3_wrinkling_against_three_dimensions(core: str) -> None:
    C, tc, tf = CORES[core]
    s, out = sandwich(tf, C, tc), {}
    for load, N in LOADS.items():
        r = s.wrinkling(N)
        if r.wavelength > 5 * tc:                                                      # crimping: SW5
            continue
        out[load] = float(1 / r.index) / _exact(s, N, float(r.theta), float(r.wavelength)) - 1
    print("SW3", core, {k: round(v, 4) for k, v in out.items()})
    assert out and max(abs(v) for v in out.values()) <= 0.03


def test_sw3b_laminated_faces_and_a_turned_core() -> None:
    """Blind: unsymmetric faces of carbon plies, the ribbons of the honeycomb at 30°, loads in all directions."""
    rng, out, ply = np.random.default_rng(11), [], CFRP.stiffness
    for angles, tc in (((45, 0, -45), 15.0), ((0, 60, 90), 25.0), ((30, -30), 10.0)):
        plies = [Ply(ply, a, 0.15) for a in angles]
        s = SandwichSection(Laminate((*plies, Ply(honeycomb(500.0, 200.0, 100.0), 30.0, tc), *plies)), len(plies))
        for _ in range(2):
            N = rng.normal(size=(2, 3))
            N[0, 0] = -abs(N[0, 0]) - 1.0
            r = s.wrinkling(N)
            out.append(float(1 / r.index) / _exact(s, N, float(r.theta), float(r.wavelength)) - 1)
    print("SW3b", np.round(out, 4))
    assert np.abs(out).max() <= 0.03


def _ritz(lam: Laminate, stress: np.ndarray, kx: float, ky: float, per_ply: list[int]) -> float:
    """The same bifurcation from the energy, with quadratic elements for U, V, W through the thickness."""
    from toporlogy.core.laminate_elasticity import _turned
    n = 2 * sum(per_ply) + 1
    K, G, e, z = np.zeros((3 * n, 3 * n)), np.zeros((3 * n, 3 * n)), 0, np.sqrt(0.6)
    for C, p, ne, s0 in zip(_turned(lam), lam.plies, per_ply, stress, strict=True):
        h, g = p.thickness / ne, -(s0 @ [kx * kx, ky * ky, 2 * kx * ky])
        for _ in range(ne):
            at = np.arange(6 * e, 6 * e + 9)
            for x, w in ((-z, 5 / 9), (0.0, 8 / 9), (z, 5 / 9)):
                N, d = [x * (x - 1) / 2, 1 - x * x, x * (x + 1) / 2], [(2 * x - 1) / h, -4 * x / h, (2 * x + 1) / h]
                B, Nm = np.zeros((6, 9)), np.zeros((3, 9))                             # xx, yy, zz, yz, xz, xy
                for i in range(3):
                    U, V, W = 3 * i, 3 * i + 1, 3 * i + 2
                    B[0, U], B[1, V], B[2, W], B[5, U], B[5, V] = -kx * N[i], -ky * N[i], d[i], -ky * N[i], -kx * N[i]
                    B[3, V], B[3, W], B[4, U], B[4, W] = d[i], ky * N[i], d[i], kx * N[i]
                    Nm[0, U] = Nm[1, V] = Nm[2, W] = N[i]
                K[np.ix_(at, at)] += 0.5 * h * w * B.T @ C @ B
                G[np.ix_(at, at)] += 0.5 * h * w * g * Nm.T @ Nm
            e += 1
    return float(1.0 / eigh(G, K, eigvals_only=True)[-1])


def test_sw4_the_exact_bifurcation() -> None:
    cf = CFRP.stiffness
    thin = Laminate.from_angles(cf, [0, 90, 90, 0], 0.25)
    kx = ky = np.pi / 100.0
    s = np.tile([-1.0, 0.0, 0.0], (4, 1))
    b = first_order_bending(LaminateSection(thin), kx, ky)
    plate = bifurcation_factor(thin, s, kx, ky) * kx ** 2 * float(b.w[0, 0]) - 1            # N k_x² W = q₀
    faces = [Ply(cf, a, 0.2) for a in (45, 0, -45)]
    lam = Laminate((*faces, Ply(honeycomb(500.0, 200.0, 100.0), 30.0, 12.0), *faces[::-1]))
    st = np.array([[-1.0, 0.2, 0.1]] * 3 + [[0.0, 0, 0]] + [[-0.4, -0.3, 0.2]] * 3)
    halves = Laminate(tuple(Ply(p.material, p.angle, p.thickness / 2) for p in lam.plies for _ in (0, 1)))
    out = []
    for wave, th in ((8.0, 0.0), (14.0, 0.4), (60.0, 1.0)):
        k = 2 * np.pi / wave * np.array([np.cos(th), np.sin(th)])
        ref = bifurcation_factor(lam, st, *k)
        out.append((bifurcation_factor(halves, np.repeat(st, 2, axis=0), *k) / ref - 1,
                    _ritz(lam, st, *k, [3, 3, 3, 30, 3, 3, 3]) / ref - 1))
    print("SW4", plate, out)
    assert abs(plate) <= 5e-4 and max(abs(a) for a, _ in out) <= 1e-7 and all(-1e-7 <= b <= 1e-4 for _, b in out)


# ------------------------------------------------------------------------------------------------- SW5, SW6
def test_sw5_crimping() -> None:
    A = np.array([[800.0, 0.0], [0.0, 300.0]])
    N = np.array([[-8.0, 0, 0], [0, -6.0, 0], [0, 0, 5.0], [4.0, 2.0, 0]])
    closed = np.abs(crimping_index(A, N) - [0.01, 0.02, 5.0 / np.sqrt(800.0 * 300.0), 0.0]).max()
    C, tc, tf = CORES["foam, thick faces"]
    s = sandwich(tf, C, tc)
    whole = LaminateSection(s.laminate).shear_stiffness
    r = s.wrinkling(BOTH)                                                             # its long waves are crimping
    same = float(crimping_index(whole, BOTH.sum(0)) / r.index) - 1
    k = 2 * np.pi / (5 * tc)
    stress = np.array([[-1.0 / tf, 0, 0], [0, 0, 0], [-1.0 / tf, 0, 0]])
    three = float(1 / crimping_index(whole, BOTH.sum(0))) / bifurcation_factor(s.laminate, stress, k, 0.0) - 1
    print("SW5", closed, same, "wavelength", r.wavelength, "against three dimensions", three)
    assert closed <= 1e-14 and abs(same) <= 0.01 and r.wavelength > 5 * tc and abs(three) <= 0.03


def test_sw6_buckling_into_the_cells() -> None:
    t, nu, cell = 0.3, 0.3, 6.35
    D = EF * t ** 3 / 12 / (1 - nu ** 2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    n1 = 2 * EF / (1 - nu ** 2) * (t / cell) ** 2 * t
    N = np.array([[-n1, 0, 0], [-0.4 * n1, -0.3 * n1, 0], [0, 0, n1], [-n1, 0.5 * n1, 0], [n1, 0, 0]])
    got, _ = dimpling_index(D, N, cell)
    iso_err = np.abs(got - [1.0, 0.7, 1.0, 1.0, 0.0]).max()
    lam = [Laminate.from_angles(CFRP.stiffness, [10 + a, 55 + a], 0.1) for a in (0.0, 37.0)]
    c, s = np.cos(np.deg2rad(37.0)), np.sin(np.deg2rad(37.0))
    n = np.array([[-3.0, 1.0], [1.0, -2.0]])
    R = np.array([[c, -s], [s, c]])
    turned = []
    for la, m in zip(lam, (n, R @ n @ R.T), strict=True):
        S = SandwichSection(Laminate((*la.plies, Ply(iso(100, 0.3), 0, 10.0), *la.plies)), 2)
        turned.append(S.dimpling([[m[0, 0], m[1, 1], m[0, 1]]] * 2, cell))
    print("SW6", iso_err, turned)
    assert iso_err <= 1e-12 and np.abs(turned[1] / turned[0] - 1).max() <= 1e-6


# ------------------------------------------------------------------------------------------------- SW7 Allen [allen_1969]
@pytest.mark.parametrize("core_bending", [
    pytest.param(False, id="as registered", marks=pytest.mark.xfail(strict=True, reason=(
        "pre-registered SW7 failed: face force 1.015 % > 1 %; the thin-face formula leaves out the bending stiffness of "
        "the core, 0.94 % here; see the complete formula"))),
    pytest.param(True, id="complete formula")])
def test_sw7_allens_strip(core_bending: bool) -> None:
    """Post hoc: ``core_bending`` adds Allen's third term E_c t_c³/12, which the registered formula left out."""
    tf, tc, Gc, L, q, nu = 0.5, 20.0, 40.0, 400.0, 0.01, 0.3
    s = sandwich(tf, iso(2.6 * Gc, 0.3), tc)
    mesh = flat_rectangle(L, 20.0, 40, 2)
    fix = held(mesh, {"left": (0, 2), "right": (2,)}) + [6 * k + c for k in range(mesh.nn) for c in (1, 3)]
    sh = LaminatedShell(mesh, LaminateSection(s.laminate), sorted(set(fix)))
    u = np.asarray(sh.solve(1.0, sh.pressure_load(q))).ravel()
    d, E1 = tc + tf, EF / (1 - nu ** 2)
    D = E1 * tf * d ** 2 / 2 + E1 * tf ** 3 / 6
    Dc = 2.6 * Gc / (1 - 0.3 ** 2) * tc ** 3 / 12 if core_bending else 0.0
    share, D = D / (D + Dc), D + Dc
    w = 5 * q * L ** 4 / 384 / D + q * L ** 2 / 8 / (Gc * d ** 2 / tc)
    deflection = float(np.abs(u.reshape(-1, 6)[:, 2]).max()) / w - 1
    x = sh.mesh.nodes[sh.mesh.facets].mean(axis=1)[:, 0]
    e = sh.strains(u)[:, 0]
    mid, quarter = np.argmin(np.abs(x - L / 2)), np.argmin(np.abs(x - L / 4))
    N = s.face_resultants(e[mid])
    M = q * x[mid] * (L - x[mid]) / 2
    face = float(np.abs(N[:, 0]).max()) / (M / d * share) - 1
    tau = float(np.abs(np.asarray(sh.shear_stresses(u, [0.0])[0])[quarter, 1, 0, 0])) / (q * (L / 2 - x[quarter]) / d) - 1
    print("SW7", core_bending, "deflection", deflection, "face force", face, "core shear", tau)
    assert max(abs(deflection), abs(face), abs(tau)) <= 0.01


# ------------------------------------------------------------------------------------------------- SW8, SW9 designs
CORE = PlyMaterial(honeycomb(1000.0, 400.0, 200.0), 5e-11, (2e-5, 2e-5), None, "honeycomb", CoreData(2.0, 1.2, 6.0))


def test_sw8_derivatives() -> None:
    v = [DesignVariable("a", -90, 90), DesignVariable("t", 0.05, 0.4), DesignVariable("c", 5.0, 40.0),
         DesignVariable("ph", -90, 90), DesignVariable("u", 0.05, 0.3)]
    lay = LayUp((DesignLayer(CFRP, "a", "t"), DesignLayer(CFRP, 90.0, "u"), DesignLayer(CFRP, "-a", "t"), DesignLayer(CORE, "ph", "c"),
                 DesignLayer(CFRP, "a", "u"), DesignLayer(CFRP, 0.0, "t")))
    mesh = flat_rectangle(300.0, 200.0, 8, 6)
    m = LaminateModel(mesh, lay, v, held(mesh, {"left": tuple(range(6))}))
    F = np.stack([m.shell.line_load(mesh.node_sets["right"], (-60.0, 25.0, 0.0)), m.shell.pressure_load(-0.02)], 1)
    fields = [SandwichIndex(k) for k in SANDWICH_MODES] + [InterlaminarIndex(part="core")]
    r = [LaminateMass(), *(Aggregated(f, "pnorm", 10.0, name=f"f{i}") for i, f in enumerate(fields))]
    st = _study(m, F, r, dT0=[-60.0, 20.0], dT1=[0.0, 1.0])
    worst = {}
    for x in (np.array([0.63, 0.4, 0.3, 0.7, 0.5]), np.array([0.2, 0.7, 0.6, 0.45, 0.3])):
        ev = st.evaluate(x)
        fd = _differences(st, x, 1e-4)
        for k, a, b in zip(["mass", *SANDWICH_MODES, "core"], np.vstack([ev.df0, ev.dg]), fd, strict=True):
            worst[k] = max(worst.get(k, 0.0), float(np.abs(a - b).max() / np.abs(b).max()))
    print("SW8", {k: f"{e:.1e}" for k, e in worst.items()})
    assert max(worst.values()) <= 1e-5


def test_sw9_the_lightest_sandwich_plate() -> None:
    """Faces and core of a simply supported square plate in compression against closed forms and SLSQP."""
    b, N0, share, factor = 500.0, 60.0, {"wrinkling": 0.5, "dimpling": 0.8}, 1.3
    al = PlyMaterial(iso(EF, 0.3), 2.7e-9, name="aluminium-like")
    foam = PlyMaterial(iso(60.0, 0.3), 1.2e-10, None, None, "foam", CoreData(cell=20.0))
    v = [DesignVariable("tf", 0.1, 1.5), DesignVariable("tc", 5.0, 50.0)]
    mesh = flat_rectangle(b, b, 24, 24)
    # the closed form has one uniform membrane force: the edges move freely in the plane, the middle lines hold the plate
    fix = held(mesh, {"left": (2, 3), "right": (2, 3), "bottom": (2, 4), "top": (2, 4)}) + \
        [6 * k + i for k, xyz in enumerate(mesh.nodes) for i in (0, 1) if abs(xyz[i] - b / 2) < 1e-9]
    model = LaminateModel(mesh, LayUp((DesignLayer(al, 0.0, "tf"),), True, DesignLayer(foam, 0.0, "tc")), v, sorted(set(fix)))
    P = N0 * b                                                                         # line_load takes the whole force
    F = model.shell.line_load(mesh.node_sets["left"], (P, 0, 0)) + model.shell.line_load(mesh.node_sets["right"], (-P, 0, 0))

    def closed(q: np.ndarray) -> dict[str, float]:
        lam = model.laminates(q)[0]
        s, C = SandwichSection(lam, 1), LaminateSection(lam)
        n = np.array([[-N0 / 2, 0, 0]] * 2)
        k2 = [(np.pi / b) ** 2 * (m * m + 1) for m in range(1, 9)]
        ks = [(np.pi * m / b) ** 2 for m in range(1, 9)]
        crit = min(C.D[0, 0] * k * k / kx / (1 + C.D[0, 0] * k / C.shear_stiffness[0, 0]) for k, kx in zip(k2, ks, strict=True))
        return {"wrinkling": float(s.wrinkling(n, share["wrinkling"]).index),
                "dimpling": float(s.dimpling(n, 20.0, share["dimpling"]).max()),
                "crimping": float(crimping_index(C.shear_stiffness, n.sum(0))), "buckling": factor * N0 / crit}

    def mass(q: np.ndarray) -> float:
        return float(b * b * (2 * q[0] * al.rho + q[1] * foam.rho))                                  # type: ignore[operator]
    ref = minimize(lambda q: mass(q) * 1e4, [0.8, 25.0], method="SLSQP", bounds=[(0.1, 1.5), (5.0, 50.0)],
                   constraints=[{"type": "ineq", "fun": lambda q: 1.0 - np.array(list(closed(q).values()))}],
                   options={"ftol": 1e-12, "maxiter": 200})
    assert ref.success
    study = laminate_study(model, F, LaminateMass(), [*sandwich_constraints(model, share), *_buckling(factor)], GCMMA())
    out = study.run(np.array([0.6, 0.6]), max_iter=40)
    q = np.array(study.interp(__import__("torch").tensor(out.x)).tolist())
    at, best = closed(q), closed(ref.x)
    print("SW9", q, mass(q), at, "SLSQP", ref.x, mass(ref.x), best)
    assert abs(mass(q) / mass(ref.x) - 1) <= 0.005 and max(at.values()) <= 1.01
    assert {k for k, x in at.items() if x > 0.98} == {k for k, x in best.items() if x > 0.98}


def _buckling(factor: float) -> list[Any]:
    from toporlogy.optimization.study import Constraint
    return [Constraint(BucklingRatio(factor, 1), 1.0)]


# ------------------------------------------------------------------------------------------------- SW10, SW11
def test_sw10_wrong_models_are_seen() -> None:
    """The checks above can tell: a core turned by 90°, the formula for two equal faces used in bending."""
    C, tc, tf = CORES["honeycomb"]
    s, t = sandwich(tf, C, tc), sandwich(tf, C, tc, angle=90.0)
    a, b = (float(crimping_index(LaminateSection(x.laminate).shear_stiffness, BOTH.sum(0))) for x in (s, t))
    r = s.wrinkling(LOADS["bending"])
    exact = _exact(s, LOADS["bending"], float(r.theta), float(r.wavelength))
    handbook = np.sqrt(2 / 3) * np.sqrt(EF / 0.91 * 1000.0 * tf / tc) * tf
    print("SW10 turned core", b / a, "handbook in bending", handbook / exact - 1)
    assert abs(b / a - 2.0) <= 0.01 and handbook / exact - 1 <= -0.15


def test_sw11_lay_ups_with_a_core_and_refusals() -> None:
    face = (DesignLayer(CFRP, 0.0, 0.2), DesignLayer(CFRP, 90.0, 0.1))
    core = DesignLayer(CORE, 0.0, "c")
    v = [DesignVariable("c", 5.0, 40.0)]
    mesh = flat_rectangle(100.0, 100.0, 2, 2)
    short, full = LayUp(face, True, core), LayUp((*face, core, *face[::-1]))
    a, b = (LaminateModel(mesh, x, v, held(mesh, {"left": tuple(range(6))})) for x in (short, full))
    assert short.core == full.core == 2 and np.array_equal(a.sections([10.0])[0].matrix, b.sections([10.0])[0].matrix)
    with pytest.raises(ValueError, match="one core"):
        LayUp((*face, core), True)
    with pytest.raises(ValueError, match="face below"):
        LayUp((core, *face))
    with pytest.raises(ValueError, match="symmetric"):
        LayUp(face, False, core)
    with pytest.raises(ValueError, match="no zone has a core"):
        sandwich_constraints(LaminateModel(mesh, LayUp((*face, DesignLayer(CFRP, 0.0, "c"))), v))
    with pytest.raises(ValueError, match="S13 and S23"):
        CoreData(S13=1.0)
    with pytest.raises(ValueError, match="mode"):
        SandwichIndex("folding")
    with pytest.raises(ValueError, match="knockdown"):
        SandwichIndex("wrinkling", 1.2)
    with pytest.raises(ValueError, match="k t_c"):
        core_support(iso(100.0, 0.3)).terms(1e-3, 0.0)
    assert [c.key for c in sandwich_constraints(a)] == [f"zone 0 {m}" for m in (*SANDWICH_MODES, "core shear")]
