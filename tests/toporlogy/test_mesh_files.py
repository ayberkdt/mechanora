"""GA1: meshes from files and to files (docs/foundations/prereg/GA1_mesh_files.md)."""
from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from _calculix import CCX, deck, run
from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.mesh import Dirichlet, ElasticProblem, box, perturb, rectangle
from toporlogy.fem.mesh.files import MeshFileError, read_mesh, read_mesh_file, renamed, write_mesh

DATA = Path(__file__).parent / "data" / "gmsh"
REF = json.loads((DATA / "gmsh_reference.json").read_text())["files"]
GOOD = sorted(f for f in REF if not f.startswith("refused"))


def problem(mesh, degree=8):
    return ElasticProblem(mesh, D_plane_stress(0.3) if mesh.dim == 2 else D_iso(0.3), degree=degree)


def measure(mesh, cells=None):
    w = problem(mesh).geom.dV
    return float((w if cells is None else w[cells]).sum())


def boundary_measure(mesh, name, degree=8):
    fg, _ = problem(mesh).facet_geometry(mesh.facet_sets[name], degree)
    return float(fg.dS.sum())


@pytest.mark.parametrize("name", GOOD)
def test_mf1_files_of_gmsh(name):
    ref, f = REF[name], read_mesh_file(DATA / name)
    m = f.mesh
    assert (m.n_cells, m.n_nodes) == (ref["cells"], ref["nodes"])
    assert m.element.lower() == name.split("_")[1] and len(np.unique(f.node_numbers)) == m.n_nodes
    assert measure(m) == pytest.approx(ref["measure"], rel=1e-12)
    for group, (dim, size) in ref["groups"].items():
        if dim == m.dim:
            assert measure(m, m.region(group)) == pytest.approx(size, rel=1e-12)
        elif dim == m.dim - 1:
            curved = group == "bore" and m.ref.degree == 2          # a root of a polynomial: no rule is exact
            assert boundary_measure(m, group, 30 if curved else 8) == pytest.approx(size, rel=1e-9 if curved else 1e-12)
            assert np.array_equal(np.unique(m.facet_nodes(m.facet_sets[group])), np.sort(m.node_sets[group]))
        else:
            assert len(m.node_sets[group]) == size
    if not ref["groups"]:
        assert set(m.regions) == {"surface_1"} and set(m.facet_sets) == {f"curve_{i}" for i in range(1, 5)}
        assert [boundary_measure(m, f"curve_{i}") for i in range(1, 5)] == pytest.approx([1.0] * 4, rel=1e-12)
    if name.startswith("plate"):
        assert np.allclose(m.points[m.node_sets["corner"][0]], [3.0, 0.0])
        r = np.linalg.norm(m.points[m.node_sets["bore"]] - [0.7, 0.5], axis=1)
        assert np.allclose(r, 0.2, atol=1e-12)                                    # curved sides: midside nodes on the circle


def dressed(element):
    m = rectangle(3, 2, 1.5, 1.0, element) if element in ("T3", "T6", "Q4", "Q9") else box(3, 2, 2, 1.5, 1.0, 0.8, element)
    m = perturb(m, 0.05, seed=3)
    m = replace(m, cell_tags=np.where(m.cell_centroids()[:, 0] < 0.5, 2, np.where(m.cell_centroids()[:, 0] < 1.0, 7, 0)),
                regions={"steel": 2, "cork": 7})
    m.node_sets["probe"] = np.array([5, 1, 9])
    return m


@pytest.mark.parametrize("kind", ["msh", "inp"])
@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_mf2_write_and_read(tmp_path, element, kind):
    m = dressed(element)
    if kind == "inp" and element == "Q9":
        with pytest.raises(ValueError, match="Abaqus has no element for Q9"):
            write_mesh(tmp_path / "m.inp", m)
        return
    f = read_mesh_file(write_mesh(tmp_path / f"m.{kind}", m))
    b, now = f.mesh, np.argsort(f.cell_numbers)                         # the file is ordered by region: old cell → now
    assert np.array_equal(b.points, m.points) and np.array_equal(b.cells[now], m.cells)
    assert set(b.regions) == set(m.regions) and set(b.facet_sets) == set(m.facet_sets)
    for name in m.regions:
        assert np.array_equal(np.sort(now[m.region(name)]), b.region(name))
    for name, v in m.facet_sets.items():
        want = np.column_stack([now[v[:, 0]], v[:, 1]])
        assert np.array_equal(b.facet_sets[name], want[np.lexsort((want[:, 1], want[:, 0]))]), name
    for name, v in m.node_sets.items():
        assert np.array_equal(b.node_sets[name], np.unique(v)), name
    assert any("no named region" in n for n in f.notes) and np.array_equal(f.node_numbers, np.arange(1, m.n_nodes + 1))


INP = """** two tetrahedra with midside nodes in the order of Abaqus, written by hand
*HEADING
 two tetrahedra
*NODE, NSET=ALL
1, 0., 0., 0.
2, 2., 0., 0.
3, 0., 2., 0.
4, 0., 0., 2.
5, 2., 2., 2.
12, 1., 0., 0.
23, 1., 1., 0.
13, 0., 1., 0.
14, 0., 0., 1.
24, 1., 0., 1.
34, 0., 1., 1.
25, 2., 1., 1.
35, 1., 2., 1.
45, 1., 1., 2.
99, 7., 7., 7.
*Element, type=C3D10,
 elset=first
1, 1, 2, 3, 4, 12, 23, 13, 14,
 24, 34
*ELEMENT, TYPE=C3D10, ELSET=second
**  left-handed on purpose: 2 4 3 5 would be right-handed ... as 2 3 4 5 it is one of the two
8, 2, 4, 3, 5, 24, 34, 23, 25, 45, 35
*NSET, NSET=line, GENERATE
12, 14, 1
*NSET, NSET=both
line, 1
*ELSET, ELSET=pair
1, 8
*SURFACE, NAME=floor, TYPE=ELEMENT
1, S1
*SURFACE, NAME=skin
first, S2
8, S4
"""


def test_mf3_abaqus_by_hand(tmp_path):
    p = tmp_path / "two.inp"
    p.write_text(INP)
    f = read_mesh_file(p)
    m = f.mesh
    assert m.element == "T10" and m.n_cells == 2 and m.n_nodes == 14 and f.cell_numbers.tolist() == [1, 8]
    assert any("1 node(s) that no cell uses" in n for n in f.notes)
    vert = m.cells[:, :4]
    assert np.allclose(m.points[m.cells], np.einsum("nv,cvd->cnd", m.ref.vertex_weights(), m.points[vert]), atol=1e-15)
    volumes = [measure(m, m.region(n)) for n in ("first", "second")]
    assert volumes == pytest.approx([8 / 6, 16 / 6], rel=1e-14)
    number = {int(n): i for i, n in enumerate(f.node_numbers)}
    assert sorted(m.node_sets["line"].tolist()) == sorted(number[i] for i in (12, 13, 14))
    assert sorted(m.node_sets["both"].tolist()) == sorted(number[i] for i in (1, 12, 13, 14))
    pr = problem(m)
    force = {n: -pr.pressure(m.facet_sets[n], 1.0).reshape(-1, 3).sum(axis=0) for n in ("floor", "skin")}  # outward area
    assert np.allclose(force["floor"], [0.0, 0.0, -2.0], atol=1e-14)
    # S2 of the first is 1-4-2 (y = 0); S4 of the second is 3-4-1 of its nodes 2 4 3 5: the triangle 3, 5, 2
    a, b, c = (np.array(v, float) for v in ((0, 2, 0), (2, 2, 2), (2, 0, 0)))
    n = np.cross(b - a, c - a) / 2
    n = n if n @ (a - np.array([0.0, 0.0, 2.0])) > 0 else -n
    assert np.allclose(force["skin"], np.array([0.0, -2.0, 0.0]) + n, atol=1e-14)
    q = tmp_path / "scaled.inp"
    q.write_text(INP)
    assert measure(read_mesh(q, scale=1e-3)) == pytest.approx(4e-9, rel=1e-13)


def test_mf3_left_handed_cells_are_turned(tmp_path):
    for element in ("T3", "T6", "Q4", "Q9", "T4", "T10", "H8"):
        m = dressed(element)
        f = write_mesh(tmp_path / "m.msh", m)
        X = m.points.copy()
        X[:, 0] *= -1.0                                                          # a mirror makes every cell left-handed
        g = write_mesh(tmp_path / "n.msh", replace(m, points=X))
        r = read_mesh_file(g)
        assert any(f"{m.n_cells} cell(s) were numbered left-handed" in n for n in r.notes)
        assert measure(r.mesh) == pytest.approx(measure(read_mesh(f)), rel=1e-13)
        for name in ("left", "right", "top"):
            assert boundary_measure(r.mesh, name) == pytest.approx(boundary_measure(m, name), rel=1e-13)


@pytest.mark.parametrize("name", ["plate_t6_v4.msh", "block_t10_v2.msh"])
def test_mf4_patch_test_and_pressure(name):
    m = read_mesh(DATA / name)
    pr = problem(m, degree=6)
    G = np.arange(1.0, m.dim ** 2 + 1).reshape(m.dim, m.dim) * 1e-3
    u = m.points @ G.T
    b = np.unique(m.cells[m.boundary_facets()[:, 0]])
    b = np.unique(m.facet_nodes(m.boundary_facets()))
    s = pr.solve(np.zeros(pr.ndof), Dirichlet([(m.dofs(b, c), u[b, c]) for c in range(m.dim)]))
    assert np.abs(s.u.reshape(-1, m.dim) - u).max() < 1e-10 * np.abs(u).max()
    side = {"plate_t6_v4.msh": "pulled", "block_t10_v2.msh": "back"}[name]
    total = pr.pressure(m.facet_sets[side], 2.5).reshape(-1, m.dim).sum(axis=0)
    want = np.zeros(m.dim)
    want[0] = -2.5 if side == "pulled" else 2.5                                   # against the outward normal, area 1
    assert np.allclose(total, want, atol=1e-10)
    bore = pr.pressure(m.facet_sets["bore"], 1.0).reshape(-1, m.dim).sum(axis=0)
    assert np.abs(bore[:2]).max() < 1e-10                                        # a closed ring: nothing across the axis


def test_mf9_the_outward_side_of_a_curved_facet():
    """Found by MF4: the side was asked at every quadrature point, and a facet that bends into its cell turned over."""
    import toporlogy.fem.mesh.kernels as kn
    for name, centre in (("block_t10_v4.msh", [1.0, 0.5]), ("plate_t6_v2.msh", [0.7, 0.5])):
        m = read_mesh(DATA / name)
        fg, f = problem(m).facet_geometry(m.facet_sets["bore"], 6)
        inward = np.asarray(centre) - fg.x[..., :2]                             # out of the body is into the hole
        assert (np.einsum("fqi,fqi->fq", fg.normal[..., :2], inward) > 0.0).all()
    m = read_mesh(DATA / "block_t10_v4.msh")
    fg, f = problem(m).facet_geometry(m.facet_sets["bore"], 6)
    away = np.einsum("fqi,fqi->fq", fg.normal, fg.x - m.cell_centroids()[f[:, 0]][:, None, :])
    assert (away < 0.0).any()                                                    # the old question answers wrongly here
    X = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, 0.9]])                          # one side bent far into the triangle
    ref = kn.get("L3")
    side = kn.facet_geometry(ref, X[None], np.array([[0.5, 0.4]]), 8)
    assert np.allclose(np.einsum("fqi,fq->i", side.normal, side.dS), [0.0, -1.0], atol=1e-14)


@pytest.mark.gmsh
def test_mf5_gmsh_reads_our_files(tmp_path):
    gmsh = pytest.importorskip("gmsh")
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        for element in ("T3", "T6", "Q4", "Q9", "T4", "T10", "H8"):
            m = dressed(element)
            gmsh.clear()
            gmsh.open(str(write_mesh(tmp_path / "m.msh", m)))
            names = {gmsh.model.getPhysicalName(d, t) for d, t in gmsh.model.getPhysicalGroups()}
            assert names >= {"steel", "cork", "left", "right", "probe"}
            types, tags, _ = gmsh.model.mesh.getElements(m.dim)
            assert sum(len(t) for t in tags) == m.n_cells
            total = 0.0
            for t in types:
                xi, w = gmsh.model.mesh.getIntegrationPoints(t, "Gauss6")
                det = np.array(gmsh.model.mesh.getJacobians(t, xi)[1]).reshape(-1, len(w))
                assert det.min() > 0.0
                total += float((det @ w).sum())
            assert total == pytest.approx(measure(m), rel=1e-12)
    finally:
        gmsh.finalize()


@pytest.mark.parametrize("element", ["T6", "Q9", "T10", "H8"])
def test_mf6_vtu_read_by_vtk(tmp_path, element):
    pytest.importorskip("vtk")
    from vtkmodules.util.numpy_support import vtk_to_numpy
    from vtkmodules.vtkCommonCore import reference
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
    m = dressed(element)
    write_mesh(tmp_path / "m.vtu", m, point_data={"x": m.points[:, 0]}, cell_data={"number": np.arange(m.n_cells)})
    r = vtkXMLUnstructuredGridReader()
    r.SetFileName(str(tmp_path / "m.vtu"))
    r.Update()
    g = r.GetOutput()
    assert g.GetNumberOfCells() == m.n_cells
    assert np.array_equal(vtk_to_numpy(g.GetCellData().GetArray("region")), m.cell_tags)
    ref = m.ref
    for c in range(0, m.n_cells, 5):                      # VTK's own shape functions give the same points
        cell = g.GetCell(c)
        x, w = [0.0] * 3, [0.0] * cell.GetNumberOfPoints()
        xi = ref.nodes[:ref.n_vertices].mean(axis=0) + 0.07 * np.arange(1, m.dim + 1)
        p = xi if ref.kind == "P" else (xi + 1.0) / 2.0                          # VTK takes [0, 1] for quads and bricks
        cell.EvaluateLocation(reference(0), [*p, *([0.0] * (3 - m.dim))], x, w)
        assert np.allclose(x[:m.dim], ref.shape(xi)[0] @ m.points[m.cells[c]], atol=1e-13)


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
@pytest.mark.parametrize("element", ["T4", "T10", "H8"])
def test_mf8_calculix_solves_our_file(tmp_path, element):
    """The sides of the surface and the order of the midside nodes, read by another team's code."""
    m = perturb(box(4, 2, 2, 2.0, 1.0, 0.8, element), 0.06, seed=5)
    p = 3.0
    path = deck(tmp_path, m, model="*MATERIAL, NAME=M\n*ELASTIC\n1000., 0.3\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M",
                step=f"*STEP\n*STATIC\n*BOUNDARY\nleft, 1, 3\n*DSLOAD\ntop, P, {p}\nright, P, {-2 * p}\n"
                     "*NODE PRINT, NSET=NALL\nU\n*END STEP")
    table = run(path)["displacements (vx,vy,vz) for set NALL"]
    pr = ElasticProblem(m, 1000.0 * D_iso(0.3), degree=2 if element == "T10" else 3)
    f = pr.pressure(m.facet_sets["top"], p) + pr.pressure(m.facet_sets["right"], -2 * p)
    u = pr.solve(f, Dirichlet([(m.dofs(m.node_sets["left"]), 0.0)])).u.reshape(-1, 3)
    assert np.array_equal(table[:, 0], np.arange(1, m.n_nodes + 1))
    assert np.abs(table[:, 1:] - u).max() < 1e-5 * np.abs(u).max()


HEAD = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
TRI = "$Nodes\n3\n1 0 0 0\n2 1 0 0\n3 0 1 0\n$EndNodes\n"


def test_mf7_refusals(tmp_path):
    def read(text, name="m.msh"):
        p = tmp_path / name
        p.write_bytes(text if isinstance(text, bytes) else text.encode())
        return read_mesh(p)
    with pytest.raises(MeshFileError, match="8-node quadrilateral"):
        read_mesh(DATA / "refused_q8_v4.msh")
    with pytest.raises(MeshFileError, match=r"cells of several types \(6 Q4, 14 T3\)"):
        read_mesh(DATA / "refused_mixed_v2.msh")
    for text, match in (
            (HEAD.replace("2.2 0", "2.2 1") + TRI, "binary"), (b"$MeshFormat\n4.1 1 8\n\x01\x00\x00", "binary"),
            (HEAD.replace("2.2", "4") + TRI, "format 4; 2.2 and 4.1"), ("nothing", r"no \$MeshFormat"),
            (HEAD + TRI, r"no complete \$Elements"),
            (HEAD + TRI + "$Elements\n1\n1 1 2 0 0 1 2\n$EndElements\n", "no triangle"),
            (HEAD + TRI + "$Elements\n1\n1 2 2 0 1 1 2 9\n$EndElements\n", "names node 9"),
            (HEAD + TRI.replace("0 1 0\n$", "0 1 1\n$") + "$Elements\n1\n1 2 2 0 1 1 2 3\n$EndElements\n", "in space"),
            (HEAD + TRI + "$Elements\n1\n1 33 2 0 1 1 2 3\n$EndElements\n", "gmsh type 33"),
            (HEAD + TRI.replace("3\n1 0", "4\n4 5 0 0\n1 0") + "$Elements\n2\n1 1 2 8 1 1 4\n2 2 2 0 1 1 2 3\n$EndElements\n",
             "are not a facet of any cell")):
        with pytest.raises(MeshFileError, match=match):
            read(text)
    for text, match in (
            (INP.replace("C3D10,\n", "C3D20,\n"), "type C3D20: the library has no such element"),
            (INP.replace("TYPE=C3D10", "TYPE=S3"), "a shell or membrane"), ("*NODE\n1, 0, 0, 0\n*INCLUDE, INPUT=a.inp\n", "INCLUDE"),
            (INP.replace("first, S2", "third, S2"), "element set 'third'"), (INP.replace("line, 1\n", "lone, 1\n"), "set 'lone'"),
            (INP.replace("1, S1", "1, SNEG"), "S1 … S6"), (INP.replace("1, S1", "77, S1"), "not a cell of the mesh"),
            (INP.replace("1, S1", "1, S5"), "side S5"), (INP.replace(" 24, 34\n", " 24\n"), "need 10 nodes"),
            (INP.replace("99, 7.", "5, 7."), "used twice"),
            ("*INSTANCE, NAME=a\n*INSTANCE, NAME=b\n" + INP, "several instances"), ("** nothing\n", r"no \*NODE"),
            (INP.replace("8, 2, 4", "1, 2, 4").replace("*ELSET, ELSET=pair\n1, 8\n", "").replace("8, S4", "1, S9"), "side S9")):
        with pytest.raises(MeshFileError, match=match):
            read(text, "m.inp")
    with pytest.raises(MeshFileError, match="only .msh"):
        read_mesh(tmp_path / "part.stl")
    with pytest.raises(ValueError, match="scale must be"):
        read_mesh(DATA / "plain_t3_v2.msh", scale=0.0)
    m = dressed("Q4")
    with pytest.raises(ValueError, match="fields are written to .vtu"):
        write_mesh(tmp_path / "m.msh", m, point_data={"a": m.points[:, 0]})
    with pytest.raises(ValueError, match=".msh, .inp or .vtu"):
        write_mesh(tmp_path / "m.obj", m)
    with pytest.raises(ValueError, match="no region 'gold'"):
        m.region("gold")
    with pytest.raises(ValueError, match="same tag"):
        replace(m, regions={"a": 1, "b": 1})
    r = renamed(m, {"left": "clamp", "steel": "iron"})
    assert set(r.regions) == {"iron", "cork"} and "clamp" in r.facet_sets and "left" not in r.node_sets
    with pytest.raises(ValueError, match="no set or region 'lefft'"):
        renamed(m, {"lefft": "clamp"})


def test_mf7_two_groups_on_one_cell(tmp_path):
    text = (DATA / "quad_q4_v4.msh").read_text()
    a = text.replace('$PhysicalNames\n2\n', '$PhysicalNames\n3\n2 9 "again"\n')
    line = next(x for x in a.splitlines() if x.endswith(" 1 1 4 1 2 3 4 "))          # the surface: one group, number 1
    a = a.replace(line, line.replace(" 1 1 4 1 2 3 4 ", " 2 1 9 4 1 2 3 4 "))
    p = tmp_path / "two.msh"
    p.write_text(a)
    with pytest.raises(MeshFileError, match="several regions at once: body, again"):
        read_mesh(p)
