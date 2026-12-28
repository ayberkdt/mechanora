"""Laminates that are heated or cold and vibrate.
Registered in docs/foundations/prereg/FD_L06_heated_laminates.md (LP1 to LP8)."""
import copy
import math
from pathlib import Path

import numpy as np
import pytest
import torch
import yaml
from test_laminate_study import CFRP, _differences, _study, held
from test_layered_solids import layered

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.directions import stiffness_of_fibres
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.stability import modes_under
from toporlogy.fem.shell import flat_rectangle, parametric_surface
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp
from toporlogy.optimization.laminate_responses import FrequencyRatio, LaminateMass

E1, E2, G12, G23, NU, RHO = 171.42e3, 9.08e3, 5.29e3, 3.13e3, 0.32, 1.57e-9
A1, A2 = -5.5e-6, 25.8e-6
EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "research" / "laminate_panel.yaml"


def ply(angle, t):
    return Ply(ElasticTensor.orthotropic(E1, E2, E2, G12, G12, G23, NU, NU, 0.45), angle, t, alpha=(A1, A2), rho=RHO)


def clt(angles, t, e1=E1, e2=E2, g=G12, nu=NU, a1=A1, a2=A2):
    """[A B; B D] and the resultants of one degree, written out here from the reduced stiffness of a ply."""
    q = e2 / e1 * nu
    Q = np.array([[e1, nu * e2, 0], [nu * e2, e2, 0], [0, 0, g * (1 - nu * q)]]) / (1 - nu * q)
    z = np.concatenate([[0.0], np.cumsum(t)]) - sum(t) / 2
    K, F = np.zeros((6, 6)), np.zeros(6)
    for a, lo, hi in zip(np.radians(angles), z[:-1], z[1:], strict=True):
        c, s = math.cos(a), math.sin(a)
        T = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])              # strains to ply axes
        Qb = T.T @ Q @ T
        al = np.linalg.solve(T, [a1, a2, 0.0])
        for i, j, p in ((0, 0, 1), (0, 1, 2), (1, 0, 2), (1, 1, 3)):
            K[3 * i:3 * i + 3, 3 * j:3 * j + 3] += Qb * (hi ** p - lo ** p) / p
        F[:3] += Qb @ al * (hi - lo)
        F[3:] += Qb @ al * (hi ** 2 - lo ** 2) / 2
    return K, F


@pytest.mark.parametrize("angles, t", [([0, 90], [0.5, 0.5]), ([30, -20, 80], [0.3, 0.2, 0.5])])
def test_lp1_free_curvature(angles, t):
    """Cooled by 100 degrees and free: the strains and curvatures of laminate theory everywhere, on crooked facets."""
    mesh = parametric_surface(lambda s, r: (100 * s + 8 * r * s, 80 * r + 5 * s * r, 0 * s), 6, 5)
    section = LaminateSection(Laminate(tuple(ply(a, h) for a, h in zip(angles, t, strict=True))))
    mid = int(np.argmin(np.linalg.norm(mesh.nodes, axis=1)))
    shell = LaminatedShell(mesh, section, [6 * mid + i for i in range(6)])
    u = np.asarray(shell.solve(1.0, shell.thermal_load(-100.0)))
    K, F = clt(angles, t)
    exact = np.linalg.solve(K, -100.0 * F)
    got = np.asarray(shell.strains(u, "gauss"))[..., :6]
    print("LP1", angles, exact[3:], np.abs(got - exact).max(axis=(0, 1)) / np.abs(exact).max(), np.abs(shell.resultants(u, -100.0, 0.0, "gauss")).max())
    scale = np.r_[np.full(3, np.abs(exact[:3]).max()), np.full(3, np.abs(exact[3:]).max())]
    assert (np.abs(got - exact) / scale).max() < 1e-6


def test_lp1_two_metals():
    """Timoshenko's strip of two metals as a plate: E' = E/(1 − ν)."""
    h1, h2, Ea, Eb, da, dT = 0.8, 1.2, 200e3, 100e3, 6e-6, 80.0
    a, b = (Ply(ElasticTensor.isotropic(E, 0.3), 0.0, t, alpha=(al, al)) for E, t, al in ((Ea, h1, 12e-6), (Eb, h2, 18e-6)))
    m, n, h = h1 / h2, Ea / Eb, h1 + h2
    kappa = 6 * da * dT * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m * m + 1 / (m * n))))
    mesh = flat_rectangle(60, 40, 6, 4)
    shell = LaminatedShell(mesh, LaminateSection(Laminate((a, b))), list(range(6)))
    e = np.asarray(shell.strains(np.asarray(shell.solve(1.0, shell.thermal_load(dT))), "gauss"))
    print("LP1 two metals", kappa, np.abs(np.abs(e[..., 3:5]) / kappa - 1).max())
    assert np.abs(np.abs(e[..., 3:5]) / kappa - 1).max() < 1e-6


def plate(n, angles=(0, 90, 90, 0), t=0.25, a=200.0, b=150.0):
    mesh = flat_rectangle(a, b, n, n)
    edges = held(mesh, {"left": (0, 1, 2, 3), "right": (0, 1, 2, 3), "bottom": (0, 1, 2, 4), "top": (0, 1, 2, 4)})
    return LaminatedShell(mesh, LaminateSection(Laminate(tuple(ply(x, t) for x in angles))), edges)


def exact_squares(dT, modes, angles=(0, 90, 90, 0), t=0.25, a=200.0, b=150.0):
    """ω² of a thin cross-ply plate on supports that do not give way in its plane, heated evenly."""
    K, F = clt(angles, [t] * len(angles))
    D, N, m = K[3:, 3:], -dT * F[:3], RHO * t * len(angles)
    return np.array([(D[0, 0] * p ** 4 + 2 * (D[0, 1] + 2 * D[2, 2]) * p ** 2 * q ** 2 + D[1, 1] * q ** 4 + N[0] * p ** 2 + N[1] * q ** 2) / m
                     for p, q in ((math.pi * i / a, math.pi * j / b) for i, j in modes)])


def critical():
    modes = [(i, j) for i in range(1, 5) for j in range(1, 5)]
    cold, slope = exact_squares(0.0, modes), exact_squares(1.0, modes) - exact_squares(0.0, modes)
    return float((-cold / slope)[slope < 0].min())


def test_lp2_heated_plate():
    """Half way to its buckling the lowest ω² is halved, the others less; cooled the plate rings higher."""
    hot, every = critical(), [(i, j) for i in range(1, 6) for j in range(1, 6)]
    for part in (0.0, 0.5, 0.9, -1.0):
        exact, off = np.sort(exact_squares(part * hot, every))[:4], []
        for n in (12, 24):
            s = plate(n)
            u = np.asarray(s.solve(1.0, s.thermal_load(part * hot)))
            w = s.modes(4, N=s.resultants(u, part * hot, 0.0, "gauss")[..., :3])[0]
            off.append(np.abs(np.sort(w) / np.sqrt(exact) - 1).max())
        print("LP2", part, part * hot, np.sqrt(exact) / 2 / np.pi, off)
        assert off[1] < 0.02 and off[1] < 0.35 * off[0]
    assert abs(np.sort(exact_squares(0.5 * hot, [(1, 1), (1, 2), (2, 1)]))[0] / np.sort(exact_squares(0.0, [(1, 1), (1, 2), (2, 1)]))[0] - 0.5) < 0.05


def test_lp3_zero_where_it_buckles():
    s = plate(12)
    N1 = s.resultants(np.asarray(s.solve(1.0, s.thermal_load(1.0))), 1.0, 0.0, "gauss")[..., :3]
    factor = s.buckling(N=N1, k=1)[0][0]
    w0 = s.modes(3)[0]
    at = [s.modes(3, N=x * factor * N1)[0] for x in (1.0, 1.0 + 1e-3, 3.0)]
    print("LP3", factor, critical(), w0, at)
    assert abs(at[0][0]) < 1e-3 * w0[0] and at[1][0] < 0 and abs(at[1][0] ** 2 / w0[0] ** 2 - 1e-3) < 2e-4 and at[2][0] < -w0[0]
    w, phi = s.modes(3, N=3 * factor * N1)
    Kt = s.assemble(s.KE) + s.geometric_matrix(3 * factor * N1)
    M = s.mass_matrix()
    r = (Kt @ phi - M @ phi * (np.sign(w) * w * w))[s.free]
    print("LP3 residual", np.abs(r).max() / np.abs((Kt @ phi)[s.free]).max())
    assert np.abs(r).max() < 1e-6 * np.abs((Kt @ phi)[s.free]).max()


def heated_study(dT, f=60.0, n=6):
    v = [DesignVariable("a", -90, 90), DesignVariable("t0", 0.1, 1.0), DesignVariable("ta", 0.1, 1.0)]
    lay = LayUp((DesignLayer(CFRP, 0.0, "t0"), DesignLayer(CFRP, "a", "ta"), DesignLayer(CFRP, "-a", "ta")), True)
    other = LayUp((DesignLayer(CFRP, "a", "ta"), DesignLayer(CFRP, 90.0, "t0"), DesignLayer(CFRP, 15.0, 0.2)))
    mesh = parametric_surface(lambda s, t: (300 * s + 20 * t, 200 * t, 6 * np.sin(np.pi * s) * t), 8, 6)
    zone = (mesh.nodes[mesh.facets].mean(axis=1)[:, 0] > 160).astype(int)
    edges = held(mesh, {k: (0, 1, 2) for k in ("left", "right", "bottom", "top")})
    model = LaminateModel(mesh, [lay, other], v, edges, zone)
    F = np.stack([model.shell.pressure_load(1e-4), 0 * model.shell.pressure_load(0.0)], axis=1)
    r = [LaminateMass(), FrequencyRatio(f, n, under=[0, 1])]
    return _study(model, F, r, dT0=[0.6 * dT, dT], dT1=[2.0, 0.0]), r[1]


@pytest.mark.parametrize("dT", [-60.0, 25.0, 400.0])
def test_lp4_derivatives(dT):
    """Angles and thicknesses of two zones, curved and crooked, pressure and two temperatures; also when it has buckled."""
    st, r = heated_study(dT)
    x = np.array([0.7, 0.35, 0.55])
    ev, fd = st.evaluate(x), _differences(st, x, 1e-4)
    G = np.vstack([ev.df0, ev.dg])
    print("LP4", dT, ev.g, r.last, G[1], np.abs(G[1] - fd[1]).max() / np.abs(fd[1]).max())
    assert np.abs(G - fd).max(axis=1) / np.abs(fd).max(axis=1) == pytest.approx(0.0, abs=1e-5)
    assert (r.last[0] < 0) == (dT == 400.0)


def test_lp5_layered_solid():
    """A clamped plate of four plies: thin solid cells, one through each ply, against the shell, cold and hot."""
    a, h, ang, th = 100.0, 1.0, [0, 90, 90, 0], [0.25] * 4
    shell_mesh = flat_rectangle(a, a, 24, 24)
    s = LaminatedShell(shell_mesh, LaminateSection(Laminate(tuple(ply(x, h * t) for x, t in zip(ang, th, strict=True)))),
                       held(shell_mesh, {k: tuple(range(6)) for k in ("left", "right", "bottom", "top")}))
    mesh, laws, frames, _ = layered((ang, th), (16, 16), lambda X: np.column_stack([a * X[:, 0], a * X[:, 1], (X[:, 2] - 0.5) * h]), 1)
    D = stiffness_of_fibres(E=(E1, E2, E2), nu=(NU, NU, 0.45), G=(G12, G12, G23))
    solid = ElasticModel(mesh, {k: Elastic(D=D, rho=RHO, alpha=(A1, A2, A2)) for k in laws}, thin=True, axes=frames)
    for side in ("left", "right", "bottom", "top"):
        solid.fix(side, "all")
    N1 = s.resultants(np.asarray(s.solve(1.0, s.thermal_load(1.0))), 1.0, 0.0, "gauss")[..., :3]
    hot = 0.5 * float(s.buckling(N=N1, k=1)[0][0])
    cold = s.modes(4)[0] / 2 / np.pi, solid.modes(4)[0]
    warm = s.modes(4, N=hot * N1)[0] / 2 / np.pi, modes_under(solid.temperature(hot, "hot").solve(), "hot", 4)[0]
    print("LP5", hot, cold, warm, [np.abs(b / x - 1).max() for x, b in (cold, warm)])
    assert np.abs(cold[1] / cold[0] - 1).max() < 0.02 and np.abs(warm[1] / warm[0] - 1).max() < 0.02
    assert warm[0][0] < 0.75 * cold[0][0]


def test_lp6_energy_and_forces_across_zones():
    """The energy of the shell is that of its plies; forces across the border of two lay-ups balance the supports."""
    mesh = flat_rectangle(120.0, 60.0, 12, 6)
    zone = (mesh.nodes[mesh.facets].mean(axis=1)[:, 0] > 60).astype(int)
    stacks = [([0, 45, -45, 90], [0.2, 0.3, 0.2, 0.4]), ([90, 30], [0.5, 0.35])]
    sections = [LaminateSection(Laminate(tuple(ply(a, t) for a, t in zip(*q, strict=True)))) for q in stacks]
    s = LaminatedShell(mesh, sections, held(mesh, {"left": tuple(range(6)), "right": (2,)}), section_of=zone)
    F, dT = s.line_load(mesh.node_sets["right"], (4000.0, 0.0, 0.0)) + s.pressure_load(2e-3), 40.0
    u = np.asarray(s.solve(1.0, F + s.thermal_load(dT)))
    total = 0.0
    dA = s.dA
    for k, stresses in enumerate(s.ply_stresses(u, dT, 0.0, "gauss")):                         # (ne, nq, plies, 2, 3)
        on = zone == k
        S = np.linalg.inv(np.array([[E1, NU * E2, 0], [NU * E2, E2, 0], [0, 0, G12 * (1 - NU * NU * E2 / E1)]]) / (1 - NU * NU * E2 / E1))
        lo, hi = stresses[..., 0, :], stresses[..., 1, :]
        w = sum(np.einsum("eqpi,ij,eqpj->eqp", x, S, y) for x, y in ((lo, lo), (hi, hi), (0.5 * (lo + hi), 0.5 * (lo + hi)), (0.5 * (lo + hi), 0.5 * (lo + hi)),
                                                                     (0.5 * (lo + hi), 0.5 * (lo + hi)), (0.5 * (lo + hi), 0.5 * (lo + hi)))) / 6
        total += 0.5 * float(np.einsum("eqp,p,eq->", w, stacks[k][1], dA[on]))
    e = np.asarray(s.strains(u, "gauss"))
    r = s.resultants(u, dT, 0.0, "gauss")
    free = np.stack([np.r_[np.linalg.solve(*clt(*q)), 0.0, 0.0] for q in stacks])[zone] * dT
    membrane = 0.5 * float(np.einsum("eqi,eqi,eq->", r[..., :6], (e - free[:, None])[..., :6], dA))
    Nx = np.array([float((r[mesh.nodes[mesh.facets].mean(axis=1)[:, 0].round(6) == x][..., 0] * dA[mesh.nodes[mesh.facets].mean(axis=1)[:, 0].round(6) == x]).sum() / 10.0)
                   for x in np.arange(5.0, 120.0, 10.0)])
    print("LP6", total / membrane - 1, Nx)
    assert abs(total / membrane - 1) < 1e-9
    assert np.abs(Nx / 4000.0 - 1).max() < 0.02


def small():
    cfg = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    cfg["domain"]["n"] = [6, 4]
    cfg["post"] = ["design"]
    return cfg


def test_lp7_from_a_file(tmp_path):
    cfg = small()
    names = [c["name"] for c in cfg["load_cases"]]
    cold = next(c["name"] for c in cfg["load_cases"] if "temperature" in c)
    plain = next(c for c in cfg["constraints"] if c["type"] == "frequency")
    more = {**plain, "under": [cold]}
    cfg["constraints"].append(more)
    a = build_setup(copy.deepcopy(cfg), []).study
    r = [c.response for c in a.constraints if isinstance(c.response, FrequencyRatio)]
    x = np.full(len(a.x0), 0.5)
    ev = a.evaluate(x)
    print("LP7", names, cold, r[0].last, r[1].last, ev.g[:3])
    assert r[0].under is None and r[1].under == [names.index(cold)] and np.isfinite(ev.dg).all()
    assert not np.allclose(r[0].last, r[1].last[:len(r[0].last)], rtol=1e-6)
    bad = small()
    bad["constraints"].append({**plain, "under": ["nowhere"]})
    with pytest.raises(ConfigError, match="names of load cases"):
        build_setup(bad, [])


def test_lp8_hot_panel_gets_another_layup():
    """The lightest panel with a lowest frequency of 60 per second: heated between supports that do not give way it
    needs more than cold, and it keeps its frequency there."""
    from toporlogy.optimization.laminate_design import laminate_study
    from toporlogy.optimization.study import Constraint
    from toporlogy.optimizers.gcmma import GCMMA
    v = [DesignVariable("a", 0, 90), DesignVariable("t0", 0.05, 1.5), DesignVariable("ta", 0.05, 1.5)]
    lay = LayUp((DesignLayer(CFRP, "a", "ta"), DesignLayer(CFRP, "-a", "ta"), DesignLayer(CFRP, 0.0, "t0")), True)
    mesh = flat_rectangle(300, 200, 10, 8)
    model = LaminateModel(mesh, lay, v, held(mesh, {k: (0, 1, 2) for k in ("left", "right", "bottom", "top")}))
    mass, seen = {}, {}
    for name, under in (("cold", None), ("hot", [0])):
        r = FrequencyRatio(60.0, 4, under=under)
        st = laminate_study(model, np.zeros((model.shell.ndof, 1)), LaminateMass(), [Constraint(r, 1.0)], GCMMA(), dT0=[40.0], max_iter=40)
        best = st.optimize()
        x = np.asarray(best.x)
        st.evaluate(x, gradients=False)
        mass[name], seen[name] = float(st.evaluate(x, gradients=False).f0), (st.constraints[0].response.last[0], x)
    print("LP8", mass, seen)
    assert mass["hot"] > 1.05 * mass["cold"] and abs(seen["hot"][0] - 60) < 3 and torch.get_num_threads() >= 1
