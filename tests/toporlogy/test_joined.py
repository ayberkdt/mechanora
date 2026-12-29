"""Solids, shells and frames as one structure (docs/foundations/prereg/GP_G6c_joined.md)."""
from __future__ import annotations

from dataclasses import replace
from typing import Any

import numpy as np
import pytest

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.joined import JoinedStructure
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.shell import ShellMesh, flat_rectangle
from toporlogy.fem.structure import ShellStructure, check_structure, motions_of_the_whole, resultant, static_solution

A, B, T = 40.0, 30.0, 3.0
STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)


def turned(seed: int) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    return q * np.sign(np.linalg.det(q)), rng.uniform(-60, 60, 3)


def solid(R: np.ndarray, t: np.ndarray, material: Elastic = STEEL, n: tuple[int, int, int] = (5, 4, 1), element: str = "T10", size: tuple[float, float, float] = (A, B, T)) -> ElasticModel:
    m = box(*n, *size, element)
    return ElasticModel(replace(m, points=m.points @ R.T + t), material)


def plate(R: np.ndarray, t: np.ndarray, nu: float = 0.3, n: tuple[int, int] = (6, 3), size: tuple[float, float] = (A, B), offset: float = 0.0, seed: int = 0) -> LaminatedShell:
    """It goes on from the face x = A of the solid; its reference surface lies ``offset`` below the middle."""
    m = flat_rectangle(size[0], size[1], *n)
    X = m.nodes.copy()
    rng = np.random.default_rng(seed)
    inner = np.setdiff1d(np.arange(m.nn), np.concatenate(list(m.node_sets.values())))
    X[inner, :2] += rng.uniform(-0.15, 0.15, (len(inner), 2)) * size[0] / n[0]
    X = X + [A, 0, T / 2 - offset]
    mesh = ShellMesh(X @ R.T + t, m.facets, m.node_sets, m.normals @ R.T)
    return LaminatedShell(mesh, LaminateSection.isotropic(STEEL.E, nu, T, rho=STEEL.rho, offset=offset), axis=R[:, 0])


def shell_on_solid(seed: int = 1, nu: float = 0.3, offset: float = 0.0, held: bool = True) -> tuple[JoinedStructure, ElasticModel, LaminatedShell, np.ndarray, np.ndarray]:
    R, t = turned(seed)
    m, s = solid(R, t, replace(STEEL, nu=nu)), plate(R, t, nu, offset=offset)
    if held:
        m.fix("left")
    j = JoinedStructure({"solid": m, "plate": ShellStructure(s)}).edge_on_face("plate", s.mesh.node_sets["left"], "solid", "right")
    return j, m, s, R, t


def beam_on_solid(seed: int = 2, nu: float = 0.3) -> tuple[JoinedStructure, ElasticModel, Frame, np.ndarray, np.ndarray]:
    R, t = turned(seed)
    m = solid(R, t, replace(STEEL, nu=nu), (4, 2, 2), size=(A, 8.0, 10.0)).fix("left")
    m.remote("end", "right", rigid=False)
    X = np.array([[A + 25.0 * i, 4.0, 5.0] for i in range(4)]) @ R.T + t
    f = Frame(X, [(i, i + 1) for i in range(3)], Section.rectangle(8.0, 10.0), replace(STEEL, nu=nu), up=R[:, 2])
    return JoinedStructure({"solid": m, "beam": f}).tie(("solid", "end"), ("beam", 0)), m, f, R, t


def beam_on_walls(seed: int = 3, nu: float = 0.3) -> tuple[JoinedStructure, LaminatedShell, Frame, np.ndarray, np.ndarray]:
    """A square tube of four walls, 30 between their middles, 2 thick, and a beam that goes on from it."""
    R, t = turned(seed)
    a, L, n, h = 30.0, 60.0, 4, 2.0
    flat = flat_rectangle(L, a, 6, n)
    P, F, k = [], [], 0
    for e1, o in (((0, 1, 0), (0, 0, 0)), ((0, 0, 1), (0, a, 0)), ((0, -1, 0), (0, a, a)), ((0, 0, -1), (0, 0, a))):
        P.append(flat.nodes[:, :1] * [1, 0, 0] + flat.nodes[:, 1:2] * np.array(e1) + np.array(o))
        F.append(flat.facets + k)
        k += flat.nn
    X, inverse = np.unique(np.round(np.concatenate(P), 9), axis=0, return_inverse=True)
    mesh = ShellMesh(X @ R.T + t, inverse.reshape(-1)[np.concatenate(F)])
    s = LaminatedShell(mesh, LaminateSection.isotropic(STEEL.E, nu, h, rho=STEEL.rho), np.concatenate([6 * np.flatnonzero(X[:, 0] < 1e-9) + c for c in range(6)]), axis=R[:, 0], crease=30.0)
    # the constants of four thin walls whose middles meet in the corners
    I = 2 * (h * a ** 3 / 12) + 2 * (a * h * (a / 2) ** 2 + a * h ** 3 / 12)
    q = Section(4 * a * h, I, I, h * a ** 3, ky=0.42, kz=0.42)
    Y = np.array([[L + 40.0 * i, a / 2, a / 2] for i in range(4)]) @ R.T + t
    f = Frame(Y, [(i, i + 1) for i in range(3)], q, replace(STEEL, nu=nu), up=R[:, 2])
    j = JoinedStructure({"walls": ShellStructure(s), "beam": f}).section(("beam", 0), "walls", np.flatnonzero(X[:, 0] > L - 1e-9))
    return j, s, f, R, t


def beam_on_patch(seed: int = 4) -> tuple[JoinedStructure, LaminatedShell, Frame]:
    """A rod that stands on the middle of a plate."""
    m = flat_rectangle(60.0, 60.0, 12, 12)
    R, t = turned(seed)
    X = m.nodes @ R.T + t
    s = LaminatedShell(ShellMesh(X, m.facets, m.node_sets, m.normals @ R.T), LaminateSection.isotropic(STEEL.E, 0.3, 2.0, rho=STEEL.rho), np.concatenate([6 * m.node_sets["left"] + c for c in range(6)]), axis=R[:, 0])
    c = m.nodes[m.facets].mean(axis=1)
    f = Frame(np.array([[30.0, 30.0, 1.0], [30.0, 30.0, 50.0]]) @ R.T + t, [(0, 1)], Section.tube(10.0), STEEL)
    return JoinedStructure({"plate": ShellStructure(s), "rod": f}).section(("rod", 0), "plate", cells=np.flatnonzero(np.abs(c[:, :2] - 30.0).max(axis=1) < 5.0)), s, f


KINDS = {"shell on solid": lambda: shell_on_solid()[0], "shell beside its middle": lambda: shell_on_solid(5, offset=1.1)[0], "beam on solid": lambda: beam_on_solid()[0],
         "beam on walls": lambda: beam_on_walls()[0], "beam on a patch": lambda: beam_on_patch()[0]}


@pytest.mark.parametrize("name", list(KINDS))
def test_js1_js2_laws_of_a_structure(name: str) -> None:
    j = KINDS[name]()
    part = "plate" if name.startswith("shell") else "rod" if "patch" in name else "beam"
    last = next(len(g.places) for g in j.unknowns() if g.owner == part and g.quantity == "displacement") - 1
    rng = np.random.default_rng(8)
    F, M = rng.uniform(-100, 100, 3), rng.uniform(-1000, 1000, 3)
    j.force((part, last), F, M)
    for law, found in check_structure(j).items():
        assert found.ok is not False, (law, found)
    # motions of the whole satisfy every equation and cost nothing
    red, K = j.reduce(["load"]), j.stiffness()
    V = motions_of_the_whole(j.unknowns())
    V = V / np.abs(V).max(axis=0)
    C = np.concatenate([a.toarray() for a, _ in j._rows]) if j.n < 3000 else np.vstack([np.asarray(a @ V) for a, _ in j._rows])
    residual = C @ V if C.shape[1] == j.n else C
    assert np.abs(residual).max() < 1e-10 * max(1.0, float(np.abs(V).max())) * 100
    assert np.abs(K @ V).max() < 1e-9 * np.abs(K).max()
    s = static_solution(j, "direct")
    f, m = resultant(j.unknowns(), s.F[:, 0])
    g, h = s.held()
    size = np.linalg.norm(F) * 200
    assert np.linalg.norm(f + g) < 1e-9 * np.linalg.norm(F) and np.linalg.norm(m + h) < 1e-9 * size
    # what the equations do on the solution is nothing: K u − f is the force of all of them together
    work = float(s.conditions[:, 0] @ s.U[:, 0])
    assert abs(work) < 1e-10 * abs(float(s.F[:, 0] @ s.U[:, 0]))
    assert s.energy() == pytest.approx(0.5 * float(s.F[:, 0] @ s.U[:, 0]), rel=1e-10)
    assert red.T.shape[1] == len(red.masters) and np.abs(red.T[red.masters] - np.eye(len(red.masters))).max() < 1e-12


@pytest.mark.parametrize("field", ["tension", "shear", "bending", "twist"])
def test_js3_patches_of_a_shell_on_a_solid(field: str) -> None:
    nu = 0.3 if field in ("tension", "shear") else 0.0
    free, m, s, R, t = shell_on_solid(6, nu, held=False)

    def u(X: np.ndarray, z: Any) -> np.ndarray:
        x, y = X[:, 0], X[:, 1]
        if field == "tension":
            return 1e-3 * np.stack([x, -nu * y, -nu * z], axis=1)
        if field == "shear":
            return 1e-3 * np.stack([y, 0 * x, 0 * x], axis=1)
        if field == "bending":
            return 1e-4 * np.stack([-x * z, 0 * x, x ** 2 / 2], axis=1)
        return 1e-4 * np.stack([-y * z, -x * z, x * y], axis=1)
    X = (m.mesh.points - t) @ R
    Y = (s.mesh.nodes - t) @ R
    exact = np.zeros(free.n)
    exact[:3 * len(X)] = (u(X, X[:, 2] - T / 2) @ R.T).ravel()
    first = free.first["plate"]
    turns = {"tension": 0 * Y, "shear": np.stack([0 * Y[:, 0], 0 * Y[:, 0], -0.5e-3 + 0 * Y[:, 0]], axis=1), "bending": 1e-4 * np.stack([0 * Y[:, 0], -Y[:, 0], 0 * Y[:, 0]], axis=1),
             "twist": 1e-4 * np.stack([Y[:, 0], -Y[:, 1], 0 * Y[:, 0]], axis=1)}[field]
    exact[first:] = np.concatenate([u(Y, 0 * Y[:, 0]) @ R.T, turns @ R.T], axis=1).ravel()
    for a, label in free._rows:
        assert np.abs(a @ exact).max() < 1e-12 * max(1.0, np.abs(exact).max()) * 100, label
    # in the mean of the equations nothing is left over at places without load
    red = free.reduce(["load"])
    r = np.asarray(red.T.T @ (free.stiffness() @ exact))
    whole = np.concatenate([g.places.repeat(3, axis=0) for g in free.unknowns()])
    order = np.concatenate([g.numbers().ravel() for g in free.unknowns()])
    place = np.empty((free.n, 3))
    place[order] = (whole - t) @ R
    at = place[red.masters]
    inner = (at[:, 0] > 1e-6) & (at[:, 0] < 2 * A - 1e-6) & (at[:, 1] > 1e-6) & (at[:, 1] < B - 1e-6)
    if field == "bending":                                                          # nothing pulls at the sides either
        inner = (at[:, 0] > 1e-6) & (at[:, 0] < 2 * A - 1e-6)
    scale = np.abs(free.stiffness() @ exact).max()
    assert inner.sum() > 50 and np.abs(r[inner]).max() < 1e-8 * scale, np.abs(r[inner]).max() / scale


@pytest.mark.parametrize("what", ["solid", "walls"])
def test_js4_patches_of_a_beam(what: str) -> None:
    j, _, f, R, t = beam_on_solid(7, 0.0) if what == "solid" else beam_on_walls(7, 0.0)
    s = f.sections[0]
    L = 40.0 + 75.0 if what == "solid" else 60.0 + 120.0
    E, M, N = STEEL.E, 5000.0, 2000.0
    # the shell knows the bending of its own walls, which a beam has in I: exact
    for k, (F, W, want) in enumerate([(N * R[:, 0], None, N * L / E / s.A * R[:, 0]), (None, M * R[:, 1], -M * L ** 2 / 2 / E / s.Iy * R[:, 2]), (None, M * R[:, 2], M * L ** 2 / 2 / E / s.Iz * R[:, 1])]):
        j.force(("beam", 3), F, W, case=str(k))
        u = static_solution(j, "direct")
        got = j.values(u, "beam", case=str(k))[3]
        limit = 1e-8 if what == "solid" or k == 0 else 1e-2
        assert np.linalg.norm(got - want) < limit * np.linalg.norm(want), (k, got @ R, want @ R)
        assert j.values(u, "beam", "rotation", str(k))[3] @ (0 * R[:, 0] if W is None else W) >= 0
    if what == "solid":
        G = E / 2
        j.force(("beam", 3), 100.0 * R[:, 2], case="v")
        w = j.values(static_solution(j, "direct"), "beam", case="v")[3] @ R[:, 2]
        assert w == pytest.approx(100 * L ** 3 / 3 / E / s.Iy + 100 * L / (G * s.A * 5 / 6), rel=5e-3)


def test_js6_springs_masses_and_hinges() -> None:
    """Two blocks held apart by springs: closed forms."""
    one = ElasticModel(box(1, 1, 1, 10.0, 10.0, 10.0, "H8"), replace(STEEL, E=STEEL.E * 1e4)).remote("p", "right")
    far = box(1, 1, 1, 10.0, 10.0, 10.0, "H8")
    two = ElasticModel(replace(far, points=far.points + [30.0, 0, 0]), replace(STEEL, E=STEEL.E * 1e4)).remote("q", "left")
    one.fix("left")
    k = {"ux": 3e4, "uy": 2e4, "uz": 1e4, "rx": 1e7, "ry": 4e6, "rz": 5e6}
    j = JoinedStructure({"a": one, "b": two}).spring(("a", "p"), ("b", "q"), k).force(("b", "q"), (100.0, 0, 0), None, "x").force(("b", "q"), (0, 0, 100.0), None, "z")
    s = static_solution(j, "direct")
    q = [np.concatenate([j.values(s, "b", quantity, c, "q")[0] for quantity in ("displacement", "rotation")]) for c in ("x", "z")]
    assert q[0][0] == pytest.approx(100 / 3e4, rel=1e-5)
    # a force at q, 10 beyond the middle of the spring: it turns by 100 · 10 / k_ry and moves by the arm of 10
    assert q[1][2] == pytest.approx(100 / 1e4 + 100 * 10 * 10 / 4e6, rel=1e-5) and q[1][4] == pytest.approx(-100 * 10 / 4e6, rel=1e-5)
    # a mass on a spring to the ground
    bar = Frame([(0, 0, 0), (50, 0, 0)], [(0, 1)], Section.tube(10.0), replace(STEEL, rho=1e-15, E=STEEL.E * 1e4))
    j = JoinedStructure({"bar": bar}).spring(("bar", 0), None, {"ux": 500.0, "uy": 1e9, "uz": 1e9, "rx": 1e9, "ry": 1e9, "rz": 1e9}).weight(("bar", 1), 2e-3, (1.0, 2.0, 3.0))
    assert j.grounded and j.modes(1)[0][0] == pytest.approx(np.sqrt(500 / 2e-3) / 2 / np.pi, rel=1e-5)
    # two bars on a line with a hinge about y between them, both ends clamped, a force at the hinge
    q = Section.rectangle(6.0, 6.0)
    left = Frame([(0, 0, 0), (100, 0, 0)], [(0, 1)], q, STEEL, up=(0, 0, 1.0)).fix(0)
    right = Frame([(100, 0, 0), (250, 0, 0)], [(0, 1)], q, STEEL, up=(0, 0, 1.0)).fix(1)
    out = {}
    for free in ((), ("ry",)):
        j = JoinedStructure({"l": left, "r": right}).tie(("l", 1), ("r", 0), free).force(("l", 1), (0, 0, -100.0))
        out[free] = -j.values(static_solution(j, "direct"), "l")[1, 2]
    G = STEEL.E / 2.6

    def stiff(L: float) -> float:                                               # a cantilever under a force at its end
        return 1 / (L ** 3 / 3 / STEEL.E / q.Iy + L / (G * q.A * 5 / 6))
    assert out[("ry",)] == pytest.approx(100 / (stiff(100) + stiff(150)), rel=1e-9) and out[()] < 0.5 * out[("ry",)]


def test_js8_what_does_not_fit() -> None:
    j, m, s, R, t = shell_on_solid()
    with pytest.raises(ValueError, match="no part"):
        j.place(("nothing", 0))
    with pytest.raises(ValueError, match="no point"):
        j.place(("solid", "nothing"))
    with pytest.raises(ValueError, match="from 0 to"):
        j.place(("plate", 10 ** 6))
    with pytest.raises(ValueError, match="no free edge"):
        j.edge_on_face("plate", [0], "solid", "right")
    with pytest.raises(ValueError, match="beyond the wall"):
        j.edge_on_face("plate", s.mesh.node_sets["left"], "solid", "top")
    with pytest.raises(ValueError, match="is no shell"):
        j.section(("plate", 0), "solid", [0, 1])
    with pytest.raises(ValueError, match="no rotations"):
        j.force(("solid", 0), None, (1, 0, 0))
    with pytest.raises(ValueError, match="free: some of"):
        j.tie(("plate", 0), ("plate", 1), ("uz",))
    with pytest.raises(ValueError, match="same point"):
        JoinedStructure({"a": m, "b": m}).tie(("a", 0), ("b", 5))
    # a solid that covers half of the edge only
    half = ElasticModel(box(2, 1, 1, A, B / 4, T, "H8"), STEEL)
    wide = plate(np.eye(3), np.zeros(3))
    with pytest.raises(ValueError, match="does not say how all nodes"):
        JoinedStructure({"s": half, "p": ShellStructure(wide)}).edge_on_face("p", wide.mesh.node_sets["left"], "s", "right")
    with pytest.raises(ValueError, match="no parts"):
        JoinedStructure({})
