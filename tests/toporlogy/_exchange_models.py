"""Small models of every kind for the tests of files (GP_G9b, GP_G9c)."""
from __future__ import annotations

import numpy as np

from toporlogy.exchange.model import (Axes, Block, EngineeringModel, Equation, Held, Layer, Load, Material, Nodes, Rigid,
                                      Section, Side, Step, Tie, Units)
from toporlogy.fem.mesh.blocks import BlockMesh, transition
from toporlogy.fem.mesh.cells import cell_kind, faces
from toporlogy.fem.mesh.mesh import Mesh

STEEL = Material(values={"E": 210e3, "nu": 0.3}, density=7.85e-9, expansion=np.full(3, 1.2e-5))
FIBRES = Material("orthotropic", {"E1": 140e3, "E2": 10e3, "E3": 9e3, "nu12": 0.3, "nu13": 0.28, "nu23": 0.4, "G12": 5e3,
                                  "G13": 4.5e3, "G23": 3.4e3}, density=1.6e-9)
UNITS = Units("mm", "N", "t", "s", "K")


def bricks(n=(4, 2, 2), size=(40.0, 10.0, 8.0), move=0.15, seed=1) -> BlockMesh:
    """A block of bricks whose inner nodes are moved."""
    g = np.stack(np.meshgrid(*[np.linspace(0.0, s, k + 1) for s, k in zip(size, n, strict=True)], indexing="ij"), -1)
    idx = np.arange(np.prod(np.array(n) + 1)).reshape(np.array(n) + 1)
    X = g.reshape(-1, 3).copy()
    inner = np.all((X > 1e-9) & (np.array(size) - 1e-9 > X), axis=1)
    X[inner] += move * np.array(size) / n * np.random.default_rng(seed).uniform(-1, 1, (int(inner.sum()), 3))
    i, j, k = (v.ravel() for v in np.meshgrid(*[np.arange(v) for v in n], indexing="ij"))
    C = np.stack([idx[i + a, j + b, k + c] for a, b, c in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1),
                                                          (1, 1, 1), (0, 1, 1))], axis=1)
    return BlockMesh(X, {"H8": C})


_PRISMS = ((0, 1, 2, 4, 5, 6), (0, 2, 3, 4, 6, 7))
_TETS = ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))


def solid_mesh(kind: str) -> BlockMesh:
    m = bricks()
    c = m.cells["H8"]
    first = {"H8": "H8", "H20": "H8", "W6": "W6", "W15": "W6", "T4": "T4", "T10": "T4", "P5": "P5", "P13": "P5"}[kind]
    if first == "P5":
        t = transition(Mesh(m.points, c, "H8"), np.arange(len(c)) % 2 == 0)
        m = t
    elif first != "H8":
        m = BlockMesh(m.points, {first: np.concatenate([c[:, list(p)] for p in (_PRISMS if first == "W6" else _TETS)])})
    return m if kind == first else m.second_degree(False)


def ends(m: BlockMesh) -> tuple[np.ndarray, np.ndarray]:
    x = m.points[:, 0]
    return np.flatnonzero(x < 1e-9), np.flatnonzero(x > x.max() - 1e-9)


def solid(kind: str, asked: str = "", material: Material = STEEL, axes: Axes | None = None) -> EngineeringModel:
    """A block held at one end: pressure on top, a force at the end, weight, rotation; then its frequencies."""
    m = solid_mesh(kind)
    first = 1
    blocks, sets = [], {}
    side: tuple[list[int], list[int]] = ([], [])
    top = m.facets_where(lambda X: X[:, 2] > 8.0 - 1e-9)
    for k, c in m.cells.items():
        ids = np.arange(first, first + len(c))
        first += len(c)
        blocks.append(Block(k, ids, 10 * c + 10, asked if k == kind else ""))
        sets[k] = ids
        if k in top:
            side[0].extend(ids[top[k][:, 0]].tolist())
            side[1].extend(top[k][:, 1].tolist())
    a, b = ends(m)
    a, b = 10 * a + 10, 10 * b + 10
    held = Held(np.repeat(a, 3), np.tile([0, 1, 2], len(a)), np.zeros(3 * len(a)))
    force = np.zeros((len(b), 6))
    force[:, 1], force[:, 2] = 3.0, -5.0
    loads = [Load("pressure", elements=side[0], sides=side[1], values=np.full(len(side[0]), 0.7)),
             Load("force", b, values=force), Load("gravity", values=np.array([[0.0, 0.0, -9.81e6]])),
             Load("spin", values=np.array([[4e4, -30.0, 5.0, 4.0, 0.0, 0.0, 1.0]]))]
    return EngineeringModel(
        Nodes(10 * np.arange(m.n_nodes) + 10, m.points), blocks, f"block of {kind}", units=UNITS, element_sets=sets,
        axes={} if axes is None else {"own": axes}, materials={"the material": material},
        sections=[Section("solid", k, "the material", axes="" if axes is None else "own") for k in sets],
        steps=[Step("bent", "static", [held], loads), Step("swings", "modes", [held], count=5)])


def surface(kind: str, n: int = 12, size: tuple[float, float] = (120.0, 60.0), bow: float = 0.0) -> BlockMesh:
    """A rectangle, bowed across its width, with triangles or quadrilaterals."""
    s, t = np.meshgrid(np.linspace(0.0, 1.0, 2 * n + 1), np.linspace(0.0, 1.0, n + 1), indexing="ij")
    X = np.column_stack([size[0] * s.ravel(), size[1] * t.ravel(), bow * np.sin(np.pi * t.ravel())])
    i, j = (v.ravel() for v in np.meshgrid(np.arange(2 * n), np.arange(n), indexing="ij"))
    a = i * (n + 1) + j
    q = np.stack([a, a + n + 1, a + n + 2, a + 1], axis=1)
    if kind[0] == "Q":
        m = BlockMesh(X, {"Q4": q})
    else:
        up = ((i + j) % 2 == 0)[:, None]
        m = BlockMesh(X, {"T3": np.concatenate([np.where(up, q[:, [0, 1, 2]], q[:, [0, 1, 3]]),
                                                np.where(up, q[:, [0, 2, 3]], q[:, [1, 2, 3]])])})
    m = m if kind in ("T3", "Q4") else m.second_degree(False)
    if bow:
        m.points[:, 2] = bow * np.sin(np.pi * m.points[:, 1] / size[1])
    return m


def flat(kind: str, role: str = "shell", asked: str = "", n: int = 12, layers: bool = False, bow: float = 0.0
         ) -> EngineeringModel:
    """A plate or a plane part held at one end: pressure and a force at the end; then frequencies for a shell."""
    m = surface(kind, n, bow=bow)
    c = m.cells[kind]
    ids = np.arange(1, len(c) + 1)
    a, b = ends(m)
    a, b = a + 1, b + 1
    k = 6 if role == "shell" else 2
    held = Held(np.repeat(a, k), np.tile(np.arange(k), len(a)), np.zeros(k * len(a)))
    force = np.zeros((len(b), 6))
    force[:, 2 if role == "shell" else 1] = 2.0 / len(b)
    loads = [Load("force", b, values=force)]
    if role == "shell":
        loads.append(Load("pressure", elements=ids, sides=np.ones(len(ids)), values=np.full(len(ids), 1e-3)))
        s = Section("shell", "plate", "" if layers else "steel", 0.0 if layers else 2.0, axes="ply" if layers else "", layers=[
            Layer("fibres", 0.5, 0.0), Layer("fibres", 0.5, 90.0), Layer("fibres", 0.5, 45.0)] if layers else [])
    else:
        edge = m.facets_with(np.zeros((0, 3), np.int64))[0] if False else None
        assert edge is None
        s = Section(role, "plate", "steel", 3.0)
    steps = [Step("bent", "static", [held], loads)] + ([Step("swings", "modes", [held], count=4)] if role == "shell" else [])
    return EngineeringModel(Nodes(np.arange(1, m.n_nodes + 1), m.points), [Block(kind, ids, c + 1, asked)], f"plate of {kind}",
                            units=UNITS, element_sets={"plate": ids}, axes={"ply": Axes()} if layers else {},
                            materials={"fibres": FIBRES} if layers else {"steel": STEEL}, sections=[s], steps=steps)


def frame(kind: str = "L2", shape: str = "rectangle", values: dict[str, float] | None = None, n: int = 20
          ) -> EngineeringModel:
    """A bent beam: along x, then along y; a force and its frequencies."""
    v = values or {"b": 6.0, "h": 10.0}
    s = np.linspace(0.0, 1.0, n + 1)
    X = np.concatenate([np.column_stack([200.0 * s, 0 * s, 0 * s]), np.column_stack([200.0 + 0 * s, 150.0 * s, 0 * s])[1:]])
    C = np.stack([np.arange(2 * n), np.arange(1, 2 * n + 1)], axis=1)
    if kind == "L3":
        m = BlockMesh(X, {"L2": C}).second_degree()
        X, C = m.points, m.cells["L3"]
    ids = np.arange(1, len(C) + 1)
    tip = int(np.argmax(X[:, 1])) + 1
    held = Held(np.ones(6), np.arange(6), np.zeros(6))
    return EngineeringModel(
        Nodes(np.arange(1, len(X) + 1), X), [Block(kind, ids, C + 1)], "bent beam", units=UNITS, element_sets={"beam": ids},
        materials={"steel": STEEL}, sections=[Section("beam", "beam", "steel", values=v, shape=shape, up=[0.0, 0.0, 1.0])],
        steps=[Step("bent", "static", [held], [Load("force", [tip], values=[[3.0, 0.0, -10.0, 0.0, 0.0, 0.0]])]),
               Step("swings", "modes", [held], count=4)])


def everything() -> EngineeringModel:
    """A model with every part of the description; not meant to be solved."""
    m = solid("H8")
    n = m.nodes.ids
    m.name, m.source, m.geometry = "all", {"file": "x"}, {"file": "part.step", "sha256": "0" * 64}
    m.node_sets = {"some": n[:4], "none": np.zeros(0, np.int64)}
    m.surfaces = {"a": Side([1, 2], [0, 1]), "b": Side(nodes=n[:3])}
    m.axes = {"round": Axes("cylindrical", [1.0, 2.0, 3.0]), "turned": Axes(angle=30.0, about=1)}
    m.node_axes = {"round": n[-3:]}
    m.blocks.append(Block("V1", [100], [[n[5]]]))
    m.element_sets["point"] = np.array([100])
    m.sections.append(Section("mass", "point", values={"m": 0.5}))
    m.materials["warm"] = Material(values={"E": 1.0, "nu": 0.1}, tables={"elastic": np.array([[0.0, 1.0, 0.1], [9.0, 2.0, 0.2]])},
                                   beyond={"PLASTIC": ["", "250., 0."]})
    m.equations = [Equation(n[:2], [0, 0], [1.0, -1.0], 0.25)]
    m.rigid = [Rigid(int(n[0]), n[1:3], (0, 1, 2)), Rigid(int(n[4]), n[5:8], kind="mean", weights=[1.0, 2.0, 1.0])]
    m.ties = [Tie("a", "b", 0.1)]
    m.histories = {"ramp": [(0.0, 0.0), (1.0, 1.0)]}
    m.warmth = [Load("temperature", n[:2], values=[20.0, 21.0])]
    m.steps[0].loads[0].history = "ramp"
    m.steps[0].settings = {"CONTROLS": ["PARAMETERS=TIME INCREMENTATION", "4, 8"]}
    return m


def corner_faces(kind: str) -> int:
    return len(faces(kind)) if cell_kind(kind).dim == 3 else 0
