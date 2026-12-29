"""GP_G9d: fields for ParaView, meshes for Code_Aster (docs/foundations/prereg/GP_G9d_fields.md)."""
from __future__ import annotations

import builtins
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from _exchange_models import STEEL, UNITS, solid, solid_mesh
from toporlogy.exchange.fields import FieldSeries, FieldStep, fields_of, write_fields, write_mail
from toporlogy.exchange.model import CellBlock, EngineeringModel, Held, LoadData, Nodes, SectionData, SideSet, Step
from toporlogy.exchange.solving import solve_step
from toporlogy.fem.mesh.cells import cell_kind, cell_kinds, faces

KINDS = ("V1", "L2", "L3", "T3", "T6", "Q4", "Q8", "Q9", "T4", "T10", "W6", "W15", "W18", "P5", "P13", "H8", "H20", "H27")


def zoo() -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Two cells of every kind, each on nodes of its own, turned and stretched."""
    points, cells, n = [], {}, 0
    A = np.array([[1.0, 0.2, 0.1], [-0.3, 1.1, 0.0], [0.15, -0.1, 0.9]])
    for i, k in enumerate(KINDS):
        ref = np.zeros((1, 3)) if k == "V1" else np.zeros((cell_kind(k).n_nodes, 3))
        if k != "V1":
            ref[:, :cell_kind(k).dim] = cell_kind(k).nodes
        cells[k] = np.zeros((2, len(ref)), np.int64)
        for j in range(2):
            points.append((ref + [3.0 * i, 3.0 * j, 0.1 * i]) @ A)
            cells[k][j] = np.arange(n, n + len(ref))
            n += len(ref)
    return np.concatenate(points), cells


def series(steps: int = 3) -> FieldSeries:
    rng = np.random.default_rng(3)
    X, cells = zoo()
    out = []
    for i in range(steps):
        cell = {name: {k: rng.normal(size=(len(c), *more)) for k, c in cells.items()} for name, more in (
            ("scalar of cells", ()), ("vector of cells", (3,)), ("tensor of cells", (9,)))}
        out.append(FieldStep(0.1 * i, f"step {i}", {"scalar": rng.normal(size=len(X)), "vector": rng.normal(size=(len(X), 3)),
                                                   "tensor": rng.normal(size=(len(X), 9))}, cell, {"scalar": "mm"}))
    return FieldSeries(X, cells, out, np.arange(len(X)) * 7 + 1, {k: 1000 * i + np.arange(len(c)) for i, (k, c) in
                                                                 enumerate(cells.items())})


def _grids(path: Path, times: list[float]) -> list[Any]:
    """The steps of a file as VTK reads them."""
    if path.suffix == ".xdmf":
        xdmf = pytest.importorskip("vtkmodules.vtkIOXdmf2")
        r = xdmf.vtkXdmfReader()
        r.SetFileName(str(path))
        r.UpdateInformation()
        out = []
        for t in times:
            r.UpdateTimeStep(t)
            g = r.GetOutputDataObject(0)
            copy = g.NewInstance()
            copy.DeepCopy(g)
            out.append(copy)
        return out
    io = pytest.importorskip("vtkmodules.vtkIOXML")
    files = [path] if path.suffix == ".vtu" else [path.with_name(d.attrib["file"]) for d in ET.parse(path).iter("DataSet")]
    out = []
    for f in files:
        r = io.vtkXMLUnstructuredGridReader()
        r.SetFileName(str(f))
        r.Update()
        out.append(r.GetOutput())
    return out


def _same_as(grid: Any, f: FieldSeries, s: FieldStep) -> None:
    from vtkmodules.util.numpy_support import vtk_to_numpy
    assert (vtk_to_numpy(grid.GetPoints().GetData()) == f.points).all()
    assert grid.GetNumberOfCells() == f.n_cells
    i = 0
    for k, c in f.cells.items():
        for row in c.tolist():
            cell = grid.GetCell(i)
            ids = [cell.GetPointId(j) for j in range(cell.GetNumberOfPoints())]
            assert sorted(ids) == sorted(row), k
            i += 1
    for name, v in s.point.items():
        assert (vtk_to_numpy(grid.GetPointData().GetArray(name)) == v).all(), name
    for name, d in s.cell.items():
        a = vtk_to_numpy(grid.GetCellData().GetArray(name))
        b = np.concatenate([d[k] for k in f.cells])
        assert a.shape == b.shape and ((a == b) | (np.isnan(a) & np.isnan(b))).all(), name


WAYS = [("a.xdmf", "hdf"), ("a.xdmf", "xml"), ("a.pvd", "hdf")]


@pytest.mark.parametrize("name, data", WAYS, ids=["xdmf with h5", "xdmf alone", "pvd"])
def test_fl1_vtk_reads_the_same_numbers(name, data, tmp_path):
    if data == "hdf" and name.endswith("xdmf"):
        pytest.importorskip("h5py")
    f = series()
    files = write_fields(tmp_path / name, f, data)
    assert all(p.is_file() for p in files) and len(files) == {"a.pvd": 4}.get(name, 1 + (data == "hdf"))
    for grid, s in zip(_grids(tmp_path / name, [q.time for q in f.steps]), f.steps, strict=True):
        _same_as(grid, f, s)


def only(f: FieldSeries, kinds: tuple[str, ...]) -> FieldSeries:
    """The cells of some kinds, with their fields."""
    s = f.steps[0]
    return FieldSeries(f.points, {k: f.cells[k] for k in kinds}, [FieldStep(s.time, s.name, s.point, {
        n: {k: d[k] for k in kinds} for n, d in s.cell.items()})], f.ids, {k: f.cell_ids[k] for k in kinds})


MESHIO = {"V1": "vertex", "L2": "line", "L3": "line3", "T3": "triangle", "T6": "triangle6", "Q4": "quad", "Q8": "quad8", "Q9": "quad9",
          "T4": "tetra", "T10": "tetra10", "W6": "wedge", "W15": "wedge15", "W18": "wedge18", "P5": "pyramid", "P13": "pyramid13",
          "H8": "hexahedron", "H20": "hexahedron20", "H27": "hexahedron27"}


@pytest.mark.parametrize("data", ["hdf", "xml"])
@pytest.mark.parametrize("kinds", [*((k,) for k in KINDS if k not in ("W15", "P13")),
                                   ("L2", "T3", "Q4", "T4", "P5", "W6", "H8")],
                         ids=[*(k for k in KINDS if k not in ("W15", "P13")), "of the first degree"])
def test_fl1_meshio_reads_one_step(kinds, data, tmp_path):
    """meshio 5.3.5 reads mixed meshes of cells of the first degree only, takes points without the count that XDMF asks
    for, and stops at W15 and P13. VTK reads them all, see above."""
    meshio = pytest.importorskip("meshio")
    pytest.importorskip("h5py")
    f = only(series(1), kinds)
    write_fields(tmp_path / "a.xdmf", f, data)
    m = meshio.read(tmp_path / "a.xdmf")
    assert (m.points == f.points).all()
    for c, (k, own) in zip(m.cells, f.cells.items(), strict=True):
        assert c.type == MESHIO[k] and (np.sort(c.data, axis=1) == np.sort(own, axis=1)).all(), k
    for name, v in f.steps[0].point.items():
        assert (np.asarray(m.point_data[name]).reshape(v.shape) == v).all()
    for name, d in f.steps[0].cell.items():
        for own, k in zip(m.cell_data[name], f.cells, strict=True):
            assert (np.asarray(own).reshape(d[k].shape) == d[k]).all(), (name, k)


@pytest.mark.parametrize("name", ["a.xdmf", "a.vtu"])
def test_fl2_the_order_of_nodes_is_that_of_vtk(name, tmp_path):
    from toporlogy.fem.mesh.blocks import BlockMesh
    f = series(1)
    write_fields(tmp_path / name, f, "xml")
    grid = _grids(tmp_path / name, [0.0])[0]
    i, seen, volume = 0, 0, {}
    for k, c in f.cells.items():
        for _ in range(len(c)):
            cell = grid.GetCell(i)
            i += 1
            for e in range(cell.GetNumberOfEdges()):
                q = cell.GetEdge(e)
                if q.GetNumberOfPoints() == 3:
                    a, b, m = (np.array(q.GetPoints().GetPoint(j)) for j in range(3))
                    assert np.abs(m - 0.5 * (a + b)).max() <= 1e-12 * np.abs(f.points).max(), k
                    seen += 1
    assert seen > 100
    size = pytest.importorskip("vtkmodules.vtkFiltersVerdict")
    from vtkmodules.util.numpy_support import vtk_to_numpy
    v = size.vtkCellSizeFilter()
    v.SetInputData(grid)
    v.Update()
    got = vtk_to_numpy(v.GetOutput().GetCellData().GetArray("Volume"))
    i = 0
    for k, c in f.cells.items():
        if k != "V1" and cell_kind(k).dim == 3:
            volume[k] = float(BlockMesh(f.points, {k: c}).measure()["all"] if "all" in BlockMesh(f.points, {k: c}).measure()
                              else sum(BlockMesh(f.points, {k: c}).measure().values()))
            assert got[i:i + len(c)].sum() == pytest.approx(volume[k], rel=1e-12), k
        i += len(c)
    assert len(volume) >= 9


def mixed_model() -> EngineeringModel:
    """A block, a sheet and a beam beside each other, all held at one end and pulled at the other."""
    m = solid("H8")
    n = int(m.nodes.ids.max())
    X = np.array([[0, 20, 0], [20, 20, 0], [40, 20, 0], [0, 30, 0], [20, 30, 0], [40, 30, 0], [0, 40, 0], [40, 40, 0]], float)
    ids = n + 1 + np.arange(8)
    m.nodes = Nodes(np.concatenate([m.nodes.ids, ids]), np.concatenate([m.nodes.points, X]))
    e = int(m.blocks[0].ids.max())
    m.blocks += [CellBlock("Q4", [e + 1, e + 2], ids[[[0, 1, 4, 3], [1, 2, 5, 4]]]), CellBlock("L2", [e + 3], ids[[[6, 7]]])]
    m.element_sets |= {"sheet": np.array([e + 1, e + 2]), "beam": np.array([e + 3])}
    m.sections += [SectionData("shell", "sheet", "the material", 1.0),
                   SectionData("beam", "beam", "the material", values={"d": 3.0}, shape="rod", up=[0.0, 0.0, 1.0])]
    held = Held(np.repeat(ids[[0, 3, 6]], 6), np.tile(np.arange(6), 3), np.zeros(18))
    for s in m.steps:
        s.held.append(held)
    m.steps[0].loads.append(LoadData("force", ids[[2, 5, 7]], values=np.tile([3.0, 1.0, 2.0, 0, 0, 0], (3, 1))))
    return m


def test_fl3_a_solved_model(tmp_path):
    from vtkmodules.util.numpy_support import vtk_to_numpy
    h5py = pytest.importorskip("h5py")
    m = mixed_model()
    a, b = solve_step(m, step=0), solve_step(m, step=1)
    f = fields_of(m, a, b)
    assert [s.name for s in f.steps][0] == "bent" and len(f.steps) == 6 and "Hz" in f.steps[1].name
    write_fields(tmp_path / "a.xdmf", f)
    grids = _grids(tmp_path / "a.xdmf", [s.time for s in f.steps])
    u = vtk_to_numpy(grids[0].GetPointData().GetArray("displacement"))
    assert (u == a.shape.at(m.nodes.ids)[:, :3]).all()
    s = vtk_to_numpy(grids[0].GetCellData().GetArray("stress")).reshape(-1, 3, 3)
    e = vtk_to_numpy(grids[0].GetCellData().GetArray("element"))
    for row, k in zip(s, e.tolist(), strict=True):
        if k in a.stress:
            xx, yy, zz, yz, xz, xy = a.stress[k]
            assert (row == [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]).all()
        else:
            assert np.isnan(row).all()
    assert np.isnan(s).any() and np.isfinite(s).any()
    for i in range(5):
        shape = vtk_to_numpy(grids[1 + i].GetPointData().GetArray("displacement"))
        assert (shape == b.modes[i].at(m.nodes.ids)[:, :3]).all()
    only = fields_of(m, b)
    assert [s.time for s in only.steps] == b.frequencies.tolist()
    with h5py.File(tmp_path / "a.h5") as h:
        d = h["steps/00000/point/displacement"]
        assert d.attrs["unit"] == "mm" and h["mesh/points"].attrs["unit"] == "mm" and h["steps/00000/cell/stress"].attrs[
            "unit"] == "N/mm^2"


# the order of nodes in R3.01.01, as places on a cell: corners and the two corners beside each middle node
ASTER = {"TETRA4": (4, []), "TETRA10": (4, [(1, 2), (2, 3), (1, 3), (1, 4), (2, 4), (3, 4)]), "PENTA6": (6, []),
         "PENTA15": (6, [(1, 2), (2, 3), (1, 3), (1, 4), (2, 5), (3, 6), (4, 5), (5, 6), (4, 6)]), "HEXA8": (8, []),
         "HEXA20": (8, [(1, 2), (2, 3), (3, 4), (4, 1), (1, 5), (2, 6), (3, 7), (4, 8), (5, 6), (6, 7), (7, 8), (8, 5)]),
         "PYRAM5": (5, []), "PYRAM13": (5, [(1, 2), (2, 3), (3, 4), (4, 1), (1, 5), (2, 5), (3, 5), (4, 5)]),
         "TRIA3": (3, []), "TRIA6": (3, [(1, 2), (2, 3), (3, 1)]), "QUAD4": (4, []),
         "QUAD8": (4, [(1, 2), (2, 3), (3, 4), (4, 1)])}


def read_mail(path: Path) -> tuple[dict[str, np.ndarray], dict[str, tuple[str, list[str]]], dict[str, tuple[str, list[str]]]]:
    """By the rules of U3.01.00: subfiles from a word to FINSF, words of at most 80 characters a line, FIN at the end."""
    lines = path.read_text(encoding="ascii").splitlines()
    assert lines[-1] == "FIN" and max(map(len, lines)) <= 80
    nodes, cells, groups = {}, {}, {}
    word, body = "", []
    for r in lines[:-1]:
        if not word:
            word = r
            body = []
        elif r.strip() != "FINSF":
            body.append(r)
        else:
            t = " ".join(body).split()
            if word == "COOR_3D":
                nodes = {t[i]: np.array(t[i + 1:i + 4], float) for i in range(0, len(t), 4)}
            elif word.startswith("GROUP"):
                kind, name = word.split(" NOM=")
                assert len(name) <= 24
                groups[name] = (kind, t)
            elif word != "TITRE":
                n = 1 + ASTER[word][0] + len(ASTER[word][1])
                for i in range(0, len(t), n):
                    cells[t[i]] = (word, t[i + 1:i + n])
            word = ""
    assert not word and all(len(k) <= 8 for k in (*nodes, *cells))
    return nodes, cells, groups


@pytest.mark.parametrize("kind", ["T4", "T10", "W6", "W15", "H8", "H20", "P5", "P13"])
def test_fl4_code_aster_by_its_manual(kind, tmp_path):
    m = solid(kind)
    side: tuple[list[int], list[int]] = ([], [])
    mesh = solid_mesh(kind)
    end = mesh.facets_where(lambda X: X[:, 0] > 40.0 - 1e-9)
    for b in m.blocks:
        for e, s in end.get(b.kind, []):
            side[0].append(int(b.ids[e]))
            side[1].append(int(s))
    m.surfaces["the end of the block, with a long name"] = SideSet(*side)
    m.node_sets["held"] = np.unique(m.steps[0].held[0].nodes)
    names = write_mail(tmp_path / "a.mail", m)
    nodes, cells, groups = read_mail(tmp_path / "a.mail")
    X = np.array(list(nodes.values()))
    assert (m.nodes.points == X).all()
    volume = 0.0
    for word, n in cells.values():
        corners, middles = ASTER[word]
        P = np.array([nodes[v] for v in n])
        for j, (a, b) in enumerate(middles):
            assert np.abs(P[corners + j] - 0.5 * (P[a - 1] + P[b - 1])).max() <= 1e-12 * 40.0, word
        if corners == 4 and word[0] == "T":
            volume += np.linalg.det(P[1:4] - P[0]) / 6.0
            assert np.linalg.det(P[1:4] - P[0]) > 0
        elif word[0] in "PH" and word[:4] != "QUAD":
            base = P[:3] if word[:3] == "PEN" else P[:4]
            normal = np.cross(base[1] - base[0], base[2] - base[0])
            assert normal @ (P[corners - 1] - P[0]) > 0, word                       # from the first face to the last corner
    area = 0.0
    kind_of, members = groups[names["the end of the block, with a long name"]]
    assert kind_of == "GROUP_MA"
    for c in members:
        P = np.array([nodes[v] for v in cells[c][1]])[:ASTER[cells[c][0]][0]]
        area += 0.5 * np.linalg.norm(np.cross(P[2] - P[0], (P[3] if len(P) == 4 else P[1]) - P[1 if len(P) == 4 else 0]))
        assert (P[:, 0] == 40.0).all()
    assert area == pytest.approx(80.0, rel=1e-12)
    assert groups[names["held"]] == ("GROUP_NO", [f"N{int(i) + 1}" for i in m.rows(m.node_sets["held"])])
    if kind[0] == "T":
        assert volume == pytest.approx(3200.0, rel=1e-12)


def test_fl5_what_is_refused(tmp_path, monkeypatch):
    f = series(2)
    with pytest.raises(ValueError, match="one step.*pvd"):
        write_fields(tmp_path / "a.vtu", f)
    with pytest.raises(ValueError, match=r"\.xdmf, \.vtu or \.pvd"):
        write_fields(tmp_path / "a.txt", f)
    with pytest.raises(ValueError, match="hdf or xml"):
        write_fields(tmp_path / "a.xdmf", f, "text")
    with pytest.raises(ValueError, match="rows are needed"):
        FieldSeries(f.points, f.cells, [FieldStep(point={"a": np.zeros(3)})])
    with pytest.raises(ValueError, match="rows are needed for the cells"):
        FieldSeries(f.points, f.cells, [FieldStep(cell={"a": {"T3": np.zeros(2)}})])
    with pytest.raises(ValueError, match="a point that is not there"):
        FieldSeries(f.points[:5], f.cells)
    with pytest.raises(ValueError, match="no cells"):
        FieldSeries(f.points, {})
    real = builtins.__import__

    def without(name, *a, **k):
        if name == "h5py":
            raise ImportError(name)
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", without)
    with pytest.raises(ImportError, match="pip install h5py"):
        write_fields(tmp_path / "a.xdmf", f)
    monkeypatch.undo()
    X, cells = zoo()
    m = EngineeringModel(Nodes(np.arange(len(X)) + 1, X), [CellBlock("H27", [1, 2], cells["H27"] + 1)])
    with pytest.raises(ValueError, match="H27 are not written for Code_Aster"):
        write_mail(tmp_path / "a.mail", m)


def test_fl4_every_kind_that_has_a_name():
    from toporlogy.exchange.fields import _ASTER, _XDMF
    assert set(_XDMF) - {"V1"} <= set(cell_kinds()) and set(_ASTER) - {"V1"} <= set(cell_kinds())
    assert STEEL.values["nu"] == 0.3 and UNITS.length == "mm" and Step().kind == "static" and len(faces("H8")) == 6
