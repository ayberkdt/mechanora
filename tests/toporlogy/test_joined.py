"""Solids, shells and frames as one structure (docs/foundations/prereg/GP_G6c_joined.md)."""
from __future__ import annotations

from dataclasses import replace
from functools import lru_cache
from typing import Any

import numpy as np
import pytest

from toporlogy.core.drawing import Outline, polygon
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.joined import JoinedStructure
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.cross_section import CrossSection, section_of
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import extrude
from toporlogy.fem.shell import ShellMesh, edge_load, flat_rectangle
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


CHANNEL = [(0.0, 0.0), (20.0, 0.0), (20.0, 2.0), (2.0, 2.0), (2.0, 38.0), (20.0, 38.0), (20.0, 40.0), (0.0, 40.0)]


@lru_cache
def channel_section() -> CrossSection:
    return section_of(Outline(polygon(CHANNEL)))


def beam_on_channel(seed: int = 6, kind: str = "walls", warping: bool = True, cells: tuple[float, int] = (6.0, 12)) -> tuple[JoinedStructure, Frame, np.ndarray, np.ndarray]:
    """A channel 40 high, 100 long, of three walls or as a solid, held at its root, and a beam that goes on from it for 150."""
    R, t = turned(seed)
    L, c = 100.0, channel_section()
    X = np.array([[L + 50.0 * i, 0.0, 0.0] for i in range(4)]) @ R.T + t
    f = Frame(X, [(i, i + 1) for i in range(3)], c.section, STEEL, up=R[:, 1])
    shape = c.warping_at if warping else None
    if kind == "solid":
        m = extrude(mesh_outline(Outline(polygon(CHANNEL)), cells[0], "T6", layers=1.0), L, cells[1])
        m = ElasticModel(replace(m, points=m.points[:, [2, 0, 1]] @ R.T + t), STEEL).fix("lower")
        m.remote("end", "upper", at=X[0], rigid=False)
        j = JoinedStructure({"solid": m, "beam": f}).tie(("solid", "end"), ("beam", 0))
        return (j.warping_on_face(("beam", 0), "solid", "upper", shape) if shape else j), f, R, t
    P, F, k = [], [], 0
    for start, way, size, n in (((0.0, 20.0, 1.0), (0, -1, 0), 19.0, 5), ((0.0, 1.0, 1.0), (0, 0, 1), 38.0, 8), ((0.0, 1.0, 39.0), (0, 1, 0), 19.0, 5)):
        flat = flat_rectangle(L, size, 24, n)
        P.append(flat.nodes[:, :1] * [1, 0, 0] + flat.nodes[:, 1:2] * np.array(way) + np.array(start))
        F.append(flat.facets + k)
        k += flat.nn
    Y, inverse = np.unique(np.round(np.concatenate(P), 9), axis=0, return_inverse=True)
    mesh = ShellMesh(Y @ R.T + t, inverse.reshape(-1)[np.concatenate(F)])
    s = LaminatedShell(mesh, LaminateSection.isotropic(STEEL.E, STEEL.nu, 2.0, rho=STEEL.rho), np.concatenate([6 * np.flatnonzero(Y[:, 0] < 1e-9) + c for c in range(6)]), axis=R[:, 0], crease=30.0)
    return JoinedStructure({"walls": ShellStructure(s), "beam": f}).section(("beam", 0), "walls", np.flatnonzero(Y[:, 0] > L - 1e-9), warping=shape), f, R, t


KINDS = {"channel on walls": lambda: beam_on_channel()[0], "channel on solid": lambda: beam_on_channel(kind="solid", cells=(20.0, 2))[0], "shell on solid": lambda: shell_on_solid()[0], "shell beside its middle": lambda: shell_on_solid(5, offset=1.1)[0], "beam on solid": lambda: beam_on_solid()[0],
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
    j, m, s, R, t = shell_on_solid(6, nu, held=False)
    G = STEEL.E / 2 / (1 + nu)

    def u(X: np.ndarray, z: Any) -> np.ndarray:
        x, y = X[:, 0], X[:, 1]
        if field == "tension":
            return 1e-3 * np.stack([x, -nu * y, -nu * z], axis=1)
        if field == "shear":
            return 1e-3 * np.stack([y, 0 * x, 0 * x], axis=1)
        if field == "bending":
            return 1e-4 * np.stack([-x * z, 0 * x, x ** 2 / 2], axis=1)
        return 1e-4 * np.stack([-y * z, -x * z, x * y], axis=1)

    def stress(X: np.ndarray, z: Any) -> np.ndarray:
        """In the plane of the plate."""
        out = np.zeros((len(X), 3, 3))
        if field in ("tension", "bending"):
            out[:, 0, 0] = STEEL.E * (1e-3 if field == "tension" else -1e-4 * z)
        else:
            out[:, 0, 1] = out[:, 1, 0] = G * (1e-3 if field == "shear" else -2e-4 * z)
        return out
    X, Y = (m.mesh.points - t) @ R, (s.mesh.nodes - t) @ R
    exact = np.zeros(j.n)
    exact[:3 * len(X)] = (u(X, X[:, 2] - T / 2) @ R.T).ravel()
    o = 0 * Y[:, 0]
    turns = {"tension": np.stack([o, o, o], axis=1), "shear": np.stack([o, o, o - 0.5e-3], axis=1), "bending": 1e-4 * np.stack([o, -Y[:, 0], o], axis=1),
             "twist": 1e-4 * np.stack([Y[:, 0], -Y[:, 1], o], axis=1)}[field]
    first = j.first["plate"]
    exact[first:] = np.concatenate([u(Y, o) @ R.T, turns @ R.T], axis=1).ravel()
    for a, label in j._rows:
        assert np.abs(a @ exact).max() < 1e-12, label
    # the loads of this state of stress: on the ends and sides of the solid, on three edges of the plate
    f = np.zeros(j.n)
    b = m.mesh.boundary_facets()
    mid = (m.mesh.points[m.mesh.facet_nodes(b)[:, :3]].mean(axis=1) - t) @ R
    for side, at, sign in ((0, 0.0, -1.0), (1, 0.0, -1.0), (1, B, 1.0), (2, 0.0, -1.0), (2, T, 1.0)):
        way = sign * np.eye(3)[side]
        g = b[np.abs(mid[:, side] - at) < 1e-9]
        f[:3 * len(X)] += np.asarray(m.problem.traction(g, lambda P, way=way: np.einsum("nij,j->ni", stress((P - t) @ R, ((P - t) @ R)[:, 2] - T / 2), way) @ R.T)).ravel()
    for edge, n, long in (("right", (1, 0, 0), B), ("bottom", (0, -1, 0), A), ("top", (0, 1, 0), A)):
        one = np.zeros((1, 3))
        N = stress(one, np.zeros(1))[0] @ np.array(n, float) * T * long
        slope = (stress(one, np.ones(1)) - stress(one, np.zeros(1)))[0] @ np.array(n, float) * T ** 3 / 12 * long
        f[first:] += edge_load(s.mesh, s.mesh.node_sets[edge], N @ R.T, np.cross([0, 0, 1.0], slope) @ R.T)
    red = j.reduce(["load"])
    K = np.asarray((red.T.T @ j.stiffness() @ red.T).todense())
    V = motions_of_the_whole(j.unknowns())
    V, _ = np.linalg.qr((V / np.abs(V).max(axis=0))[red.masters])
    r = red.T.T @ f
    assert np.abs(V.T @ r).max() < 1e-9 * np.abs(r).sum()                                     # loads in balance
    z = np.linalg.solve(np.block([[K, V], [V.T, np.zeros((6, 6))]]), np.concatenate([r, np.zeros(6)]))[:-6]
    got = np.asarray(red.T @ z)
    W = motions_of_the_whole(j.unknowns())
    off = got - exact
    off = off - W @ np.linalg.lstsq(W, off, rcond=None)[0]
    assert np.abs(off).max() < 1e-8 * np.abs(exact).max(), np.abs(off).max() / np.abs(exact).max()


@pytest.mark.parametrize("what", ["solid", "walls"])
def test_js4_patches_of_a_beam(what: str) -> None:
    j, _, f, R, t = beam_on_solid(7, 0.0) if what == "solid" else beam_on_walls(7, 0.0)
    s = f.sections[0]
    L = 40.0 + 75.0 if what == "solid" else 60.0 + 120.0
    E, M, N = STEEL.E, 5000.0, 2000.0
    # the shell knows the bending of its own walls, which a beam has in I: exact
    for k, (F, W, want) in enumerate([(N * R[:, 0], None, N * L / E / s.A * R[:, 0]), (None, M * R[:, 1], -M * L ** 2 / 2 / E / s.Iz * R[:, 2]), (None, M * R[:, 2], M * L ** 2 / 2 / E / s.Iy * R[:, 1])]):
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
        assert w == pytest.approx(100 * L ** 3 / 3 / E / s.Iz + 100 * L / (G * s.A * 5 / 6), rel=5e-3)


@pytest.mark.parametrize("kind", ["walls", "solid"])
def test_js9_the_warping_goes_on(kind: str) -> None:
    """31 December 2026. A torque at the end of a channel that is held at its root. As one beam, or the first 100 of 250 as walls or as a solid: the
    end turns by the same angle. If the joint does not pass the warping on, it turns by a third more or worse, and nothing in the
    answer says so."""
    c = channel_section()
    whole = Frame([[0.0, 0.0, 0.0], [250.0, 0.0, 0.0]], [[0, 1]], c.section, STEEL, up=(0.0, 1.0, 0.0)).fix(0)
    want = whole.force(1, moment=(2e4, 0.0, 0.0)).solve().rotation()[1, 0]
    off = []
    for warping in (True, False):
        j, _, R, _ = beam_on_channel(9, kind, warping)
        j.force(("beam", 3), None, 2e4 * R[:, 0])
        off.append(float(j.values(static_solution(j, "direct"), "beam", "rotation")[3] @ R[:, 0]) / want - 1)
    print("JS9", kind, "with the warping", off[0], "without", off[1])
    assert abs(off[0]) < 0.03 and off[1] > 0.3


def test_js6_springs_masses_and_hinges() -> None:
    """Two blocks held apart by springs: closed forms."""
    one = ElasticModel(box(1, 1, 1, 10.0, 10.0, 10.0, "H8"), replace(STEEL, E=STEEL.E * 1e4)).remote("p", "right")
    far = box(1, 1, 1, 10.0, 10.0, 10.0, "H8")
    two = ElasticModel(replace(far, points=far.points + [30.0, 0, 0]), replace(STEEL, E=STEEL.E * 1e4)).remote("q", "left")
    one.fix("left")
    k = {"ux": 3e4, "uy": 2e4, "uz": 1e4, "rx": 1e7, "ry": 4e6, "rz": 5e6}
    j = JoinedStructure({"a": one, "b": two}).spring(("a", "p"), ("b", "q"), k).force(("b", "q"), (100.0, 0, 0), None, "x").force(("b", "q"), (0, 0, 100.0), None, "z")
    s = static_solution(j, "direct")
    q = []
    for c in ("x", "z"):                                                       # how q moves as seen from p
        (up, tp), (uq, tq) = ((j.values(s, part, "displacement", c, at)[0], j.values(s, part, "rotation", c, at)[0]) for part, at in (("a", "p"), ("b", "q")))
        q.append(np.concatenate([uq - up - np.cross(tp, [20.0, 0, 0]), tq - tp]))
    assert q[0][0] == pytest.approx(100 / 3e4, rel=1e-9)
    # a force at q, 10 beyond the middle of the spring: it turns by 100 · 10 / k_ry and moves by the arm of 10
    assert q[1][2] == pytest.approx(100 / 1e4 + 100 * 10 * 10 / 4e6, rel=1e-9) and q[1][4] == pytest.approx(-100 * 10 / 4e6, rel=1e-9)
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
    with pytest.raises(ValueError, match="no member with a section that warps"):
        beam_on_walls()[0].tie(("beam", 0), ("beam", 1), warping=True)
    with pytest.raises(ValueError, match="same point"):
        JoinedStructure({"a": m, "b": m}).tie(("a", 0), ("b", 5))
    # a solid that covers half of the edge only
    half = ElasticModel(box(2, 1, 1, A, B / 4, T, "H8"), STEEL)
    wide = plate(np.eye(3), np.zeros(3))
    with pytest.raises(ValueError, match="does not say how all nodes"):
        JoinedStructure({"s": half, "p": ShellStructure(wide)}).edge_on_face("p", wide.mesh.node_sets["left"], "s", "right")
    with pytest.raises(ValueError, match="no parts"):
        JoinedStructure({})
