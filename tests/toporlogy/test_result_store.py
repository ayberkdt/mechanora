"""GP_G13a: one place for results (docs/foundations/prereg/GP_G13a_result_store.md)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import textwrap
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test
from toporlogy.exchange.result_store import Origin, ResultFile, ResultWriter, WrongModel
from toporlogy.fem.mesh.mesh import box

h5py = pytest.importorskip("h5py")
SAID = Origin(model="abc123", units={"length": "mm", "force": "N", "time": "s"}, material="steel", solver={"method": "direct"},
              assumptions=("small strains",), tolerances={"residual": 1e-10}, warnings=("coarse",), status="checked")
RNG = np.random.default_rng(13)


def test_rs1_every_place_and_kind(tmp_path: Path) -> None:
    m = box(6, 5, 4, 6.0, 5.0, 4.0, element="H8")
    faces = {"left/one": m.facets_where(lambda X: X[:, 0] < 1e-9), "right": m.facets_where(lambda X: X[:, 0] > 6 - 1e-9)}
    rows = {"node": m.n_nodes, "cell": m.n_cells, "point": m.n_cells, "face": 2, "part": 1, "model": 1}
    held: dict[str, np.ndarray] = {}
    with ResultWriter(tmp_path / "all.h5", SAID) as w:
        w.mesh("part", m.points, {"H8": m.cells}, geometry="geo1", faces=faces, places={"left foot": np.eye(4), "right foot": 2 * np.eye(4)})
        w.steps("t", "time", "s")
        for place, n in rows.items():
            for t in ("f4", "f8", "c8", "c16"):
                for shape in ((), (3,), (3, 3)):
                    name = f"{place} {t} {len(shape)}"
                    a = RNG.normal(size=(4, n, *((8,) if place == "point" else ()), *shape))
                    a = (a + 1j * RNG.normal(size=a.shape) if t[0] == "c" else a).astype(t)
                    f = w.field(name, place, shape, "MPa", mesh="" if place == "model" else "part", steps="t", dtype=t,
                                points=8 if place == "point" else None, labels=("a", "b"))
                    for k in range(4):
                        cut = int(RNG.integers(0, n + 1))
                        f.append(0.5 * k, a[k] if k % 2 else ((slice(0, cut), a[k, :cut]), (slice(cut, n), a[k, cut:])))
                    held[name] = a
    with ResultFile(tmp_path / "all.h5") as r:
        assert r.check() == [] and r.complete and r.origin.assumptions == ("small strains",) and r.origin.solver == {"method": "direct"}
        assert set(r.fields) == set(held) and {"numpy", "h5py", "toporlogy"} <= set(r.origin.programs)
        X, cells = r.mesh("part")
        assert np.array_equal(X, m.points) and np.array_equal(cells["H8"], m.cells)
        assert all(np.array_equal(v, faces[k]) for k, v in r.named("part").items()) and set(r.named("part")) == set(faces)
        assert set(r.named("part", "places")) == {"left foot", "right foot"}
        for name, a in held.items():
            f = r.field(name)
            assert f.unit == "MPa" and f.kind == "time s" and f.steps.tolist() == [0.0, 0.5, 1.0, 1.5] and f.origin.model == "abc123"
            assert f.shape == a.shape and f.read(2).dtype == a.dtype and np.array_equal(f.read(-1), a[-1])
            some = np.unique(RNG.integers(0, a.shape[1], 3))
            assert np.array_equal(f.history(some), a[:, some]) and np.array_equal(f.read(1, slice(0, 2)), a[1, :2])
            again = np.zeros_like(a)
            for k, i, v in f.pieces():
                again[k, i] = v
            assert np.array_equal(again, a)
    print("RS1", len(held), "fields")


BIG = """
import resource, sys
import numpy as np
from toporlogy.exchange.result_store import Origin, ResultFile, ResultWriter
import h5py

path, nodes, steps = sys.argv[1], 220_000, 300
def of(name):
    return int(next(q for q in open("/proc/self/status") if q.startswith(name)).split()[1]) * 1024
resource.setrlimit(resource.RLIMIT_DATA, (of("VmData") + 350 * 2 ** 20,) * 2)
def value(k, i):                                   # what the field is made of
    return np.stack([np.sin(1e-3 * i + k), np.cos(2e-3 * i) * k, 1e-6 * i * k], axis=1)
if sys.argv[2] == "whole":
    np.zeros((steps, nodes, 3)) + 1.0
    print("whole array fits")
    sys.exit(0)
print("start", of("VmHWM") / 1e6)
with ResultWriter(path, Origin(model="big", units={"length": "mm", "force": "N"}), compress=False) as w:
    w.steps("t", "time", "s")
    w.mesh("part", np.random.default_rng(0).normal(size=(nodes, 3)), {"V1": np.arange(nodes)[:, None]})
    f = w.field("u", "node", (3,), "mm", mesh="part", steps="t")
    for k in range(steps):
        f.append(0.1 * k, ((slice(i, min(i + 20_000, nodes)), value(k, np.arange(i, min(i + 20_000, nodes)))) for i in range(0, nodes, 20_000)))
import os
print("size", os.path.getsize(path) / 1e9)
with ResultFile(path) as r:
    f = r.field("u")
    who = np.array([5, 70_001, 219_999])
    h = f.history(who)
    print("history", all(np.array_equal(h[k], value(k, who)) for k in range(steps)))
    print("part", np.array_equal(f.read(17, slice(1000, 90_000)), value(17, np.arange(1000, 90_000))))
    v, k, i = f.extreme()
    best = max((float(np.abs(value(k, np.arange(nodes))).max()), k) for k in range(steps - 3, steps))
    print("extreme", (v, k) == best and v == np.abs(value(k, np.array([i]))).max())
print("peak", of("VmHWM") / 1e6)
"""


@pytest.mark.slow
@pytest.mark.skipif(sys.platform != "linux", reason="the limit of the memory is that of Linux")
def test_rs2_larger_than_the_memory(tmp_path: Path) -> None:
    (tmp_path / "big.py").write_text(BIG)
    root = Path(__file__).resolve().parents[2]
    whole, p = (subprocess.run([sys.executable, str(tmp_path / "big.py"), str(tmp_path / "big.h5"), how], capture_output=True, text=True,
                               timeout=900, env={**os.environ, "PYTHONPATH": str(root / "src"), "OPENBLAS_NUM_THREADS": "1"}, check=False)
                for how in ("whole", "pieces"))
    print("RS2 whole:", whole.returncode, whole.stderr[-120:].strip(), "pieces:", p.stdout.replace("\n", "; "), p.stderr[-800:])
    assert whole.returncode != 0 and "fits" not in whole.stdout and "allocate" in whole.stderr
    said = dict(line.rsplit(" ", 1) for line in p.stdout.splitlines())
    assert p.returncode == 0 and float(said["size"]) > 1.5
    assert said["history"] == said["part"] == said["extreme"] == "True"
    assert float(said["peak"]) - float(said["start"]) < 350.0 and float(said["peak"]) < 1e3 * float(said["size"]) / 2     # see the record


def test_rs3_vtk_reads_the_index(tmp_path: Path) -> None:
    xdmf = pytest.importorskip("vtkmodules.vtkIOXdmf2")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    from toporlogy.exchange.fields import write_fields
    from toporlogy.fem.mesh.files import vtk_block
    X = RNG.normal(size=(40, 3))
    cells = {"T10": RNG.permuted(np.tile(np.arange(40), (3, 1)), axis=1)[:, :10], "H8": RNG.permuted(np.tile(np.arange(40), (4, 1)), axis=1)[:, :8],
             "T3": RNG.permuted(np.tile(np.arange(40), (2, 1)), axis=1)[:, :3]}
    for kinds in (cells, {"T10": cells["T10"]}):
        n = sum(map(len, kinds.values()))
        path = tmp_path / f"r{len(kinds)}.h5"
        u, z, s = RNG.normal(size=(3, 40, 3)), RNG.normal(size=(3, 40)) + 1j * RNG.normal(size=(3, 40)), RNG.normal(size=(3, n, 3, 3))
        zc = RNG.normal(size=(3, n, 3)) + 1j * RNG.normal(size=(3, n, 3))
        with ResultWriter(path, SAID) as w:
            w.mesh("part", X, kinds)
            w.steps("f", "frequency", "Hz")
            for name, a, place in (("u", u, "node"), ("p", z, "node"), ("s", s, "cell"), ("q", zc, "cell")):
                q = w.field(name, place, a.shape[2:], "mm", mesh="part", steps="f", dtype=a.dtype)
                for k in range(3):
                    q.append(100.0 + k, a[k])
        with ResultFile(path) as r:
            r.index(path.with_suffix(".xdmf"), "part")
            whole = write_fields(tmp_path / f"copy{len(kinds)}.xdmf", r.series("part"))[0]
            with pytest.raises(ValueError, match="folder"):
                r.index(tmp_path / "elsewhere" / "a.xdmf", "part")
        for file in (path.with_suffix(".xdmf"), whole):
            reader = xdmf.vtkXdmfReader()
            reader.SetFileName(str(file))
            reader.UpdateInformation()
            info = reader.GetOutputInformation(0)
            times = info.Get(type(reader.GetExecutive()).TIME_STEPS())
            assert list(times) == [100.0, 101.0, 102.0]
            for k, t in enumerate(times):
                reader.UpdateTimeStep(t)
                g = reader.GetOutputDataObject(0)
                pd, cd = g.GetPointData(), g.GetCellData()
                assert np.array_equal(vtk_to_numpy(g.GetPoints().GetData()), X) and g.GetNumberOfCells() == n
                at = 0
                for kind, c in kinds.items():
                    code, order = vtk_block(kind, c)
                    for row in order:
                        ids = g.GetCell(at).GetPointIds()
                        assert g.GetCellType(at) == code and [ids.GetId(j) for j in range(len(row))] == row.tolist()
                        at += 1
                assert np.array_equal(vtk_to_numpy(pd.GetArray("u")), u[k])
                assert np.array_equal(vtk_to_numpy(pd.GetArray("p (real)")), z[k].real)
                assert np.array_equal(vtk_to_numpy(pd.GetArray("p (imaginary)")), z[k].imag)
                assert np.array_equal(vtk_to_numpy(cd.GetArray("s")).reshape(-1, 3, 3), s[k])
                assert np.array_equal(vtk_to_numpy(cd.GetArray("q (imaginary)")), zc[k].imag)
    print("RS3 read", len(cells), "kinds")


def _small(path: Path, model: str = "abc123", scale: float = 1.0) -> Any:
    m = box(2, 2, 2, scale, 1.0, 1.0, element="H8")
    with ResultWriter(path, Origin(model=model, units={"length": "mm", "force": "N"})) as w:
        d = w.mesh("part", m.points, {"H8": m.cells}, geometry="geo1")
        w.mesh("other", 2 * m.points, {"H8": m.cells}, geometry="geo2")
        w.field("u", "node", (3,), "mm", mesh="part").append(0.0, m.points)
    return d


def test_rs4_whose_results(tmp_path: Path) -> None:
    p = tmp_path / "a.h5"
    d = _small(p)
    with ResultFile(p) as r:
        assert r.expect(model="abc123", geometry="geo2", mesh=d) is r and r.check() == []
        for q in ({"model": "abc124"}, {"geometry": "geo3"}, {"mesh": "0" * 16}):
            with pytest.raises(WrongModel, match=next(iter(q.values()))):
                r.expect(**q)                                                                                  # type: ignore[arg-type]
    with pytest.raises(FileExistsError, match="replace"):
        _small(p)
    with h5py.File(p, "r+") as f:                                                                  # one coordinate, one unit
        f["meshes/part/points"][3, 0] = np.nextafter(f["meshes/part/points"][3, 0], 9.0)
    with ResultFile(p) as r:
        assert r.check() == ["the mesh 'part' was changed after its digest was made"]
    _small(tmp_path / "b.h5")
    with h5py.File(tmp_path / "b.h5", "r+") as f:
        f["fields/u"].attrs["mesh"] = "other"
    with ResultFile(tmp_path / "b.h5") as r:
        assert r.check() == ["the field 'u' belongs to another mesh than 'other'"]
    with pytest.raises(ZeroDivisionError), ResultWriter(tmp_path / "c.h5", SAID) as w:
        w.steps("t", "time", "s")
        a, b = (w.field(n, "model", (), "J", steps="t") for n in "ab")
        a.append(0.0, np.zeros(1))
        b.append(0.0, np.zeros(1))
        a.append(1.0, np.zeros(1))
        1 / 0                                                                                                        # noqa: B018
    with ResultFile(tmp_path / "c.h5") as r:
        assert not r.complete and r.check() == ["the writing was not finished", "the field 'b' has 1 of 2 steps"]
    (tmp_path / "x.h5").write_bytes(b"no hdf5 at all")
    with pytest.raises(OSError):
        ResultFile(tmp_path / "x.h5")
    with h5py.File(tmp_path / "y.h5", "w") as f:
        f.create_group("fields")
    with pytest.raises(ValueError, match="no file of results"):
        ResultFile(tmp_path / "y.h5")


@pytest.mark.skipif(sys.platform == "win32", reason="kills a process by a signal")
def test_rs4_a_process_that_is_killed(tmp_path: Path) -> None:
    code = textwrap.dedent("""
        import os, signal, sys
        import numpy as np
        from toporlogy.exchange.result_store import Origin, ResultWriter
        w = ResultWriter(sys.argv[1], Origin(model="m", units={"length": "mm", "force": "N"}))
        w.steps("t", "time", "s")
        f = w.field("e", "model", (), "J", steps="t")
        for k in range(5):
            f.append(float(k), np.ones(1))
        w.file.flush()
        f.append(5.0, np.ones(1))
        os.kill(os.getpid(), signal.SIGKILL)
        """)
    root = Path(__file__).resolve().parents[2]
    p = subprocess.run([sys.executable, "-c", code, str(tmp_path / "k.h5")], env={**os.environ, "PYTHONPATH": str(root / "src")}, check=False)
    assert p.returncode != 0
    try:                                                      # HDF5 may refuse it, or the file says that it is not finished
        with ResultFile(tmp_path / "k.h5") as r:
            assert "the writing was not finished" in r.check()
            print("RS4 killed: opened,", r.check())
    except OSError as e:
        print("RS4 killed: refused by HDF5,", str(e)[:80])


@cad_test
def test_rs5_a_cad_part_through_its_analyses(tmp_path: Path) -> None:
    pytest.importorskip("gmsh")
    from _cad_templates import DESIGNS
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    from toporlogy.fem.mesh.stability import buckling
    from toporlogy.workflow.meshing import mesh_part
    part = DESIGNS["hanger"].make().part()
    pm = mesh_part(part, 6.0)
    m = pm.mesh
    E = ElasticModel(m, Elastic(E=210e3, nu=0.3, rho=7.85e-9))
    root, bore = (np.concatenate([m.facet_sets[f"face {k}"] for k in part.faces_called(q)]) for q in ("root", "bore"))
    E.fix(root)
    loads = {"pull": (6000.0, 0.0, 0.0), "side": (0.0, 900.0, 0.0), "push": (-6000.0, 0.0, 0.0)}
    for k, v in loads.items():
        E.force(bore, v, case=k)
    s = E.solve()
    f, V = E.modes(4)
    b = buckling(s, "push", 2)
    omega = np.linspace(0.0, 1.5 * f[0], 5)
    with ResultWriter(tmp_path / "part.h5", Origin(model=E.fingerprint(), units={"length": "mm", "force": "N", "time": "s"})) as w:
        w.mesh("part", m.points, {m.element: m.cells}, geometry=part.fingerprint,
               faces={q: np.concatenate([m.facet_sets[f"face {k}"] for k in part.faces_called(q)]) for q in ("root", "bore")})
        w.steps("cases", "case")
        w.steps("modes", "mode", "Hz")
        w.steps("sweep", "frequency", "Hz")
        w.steps("factors", "load factor")
        u = w.field("displacement", "node", (3,), "mm", mesh="part", steps="cases")
        S = w.field("stress", "point", (6,), "MPa", mesh="part", steps="cases", points=s.full_stress("pull").shape[1])
        for i, c in enumerate(loads):
            u.append(float(i), s.displacement(c), c)
            S.append(float(i), s.full_stress(c), c)
        q = w.field("shape", "node", (3,), "1", mesh="part", steps="modes")
        for i in range(4):
            q.append(float(f[i]), V[:, :, i])
        q = w.field("buckling", "node", (3,), "1", mesh="part", steps="factors")
        for i in range(2):
            q.append(float(b.factors[i]), b.shapes[:, :, i])
        z = w.field("response", "node", (3,), "mm", mesh="part", steps="sweep", dtype=complex)
        held = []
        for o in omega:                                                       # by its modes, with 2 % of structural damping
            g = np.einsum("nik,ni->k", V, np.asarray(s.F[: 3 * m.n_nodes, 0]).reshape(-1, 3))
            a = g / ((2 * np.pi * f) ** 2 * (1 + 0.02j) - (2 * np.pi * o) ** 2)
            held.append(np.einsum("nik,k->ni", V, a))
            z.append(float(o), held[-1])
    with ResultFile(tmp_path / "part.h5") as r:
        r.expect(geometry=part.fingerprint)
        assert r.check() == []
        X, cells = r.mesh("part")
        T, c, where = r.field("stress"), cells["T10"], r.named("part")
        assert T.names == ("pull", "side", "push") and np.array_equal(T.read(0), s.full_stress("pull"))
        # the force through the held face from nothing but the file: ∫ σ·∇N over its cells is the force at each node
        from toporlogy.fem.mesh import kernels as kn
        from toporlogy.fem.mesh.mesh import Mesh
        M = Mesh(X, c, "T10")
        g = kn.geometry(M.ref, X[c], kn.cell_rule(M.ref, X[c]))
        held_nodes = np.unique(M.facet_nodes(where["root"]))
        for i, case in enumerate(("pull", "side")):
            t = T.read(i)[..., [0, 5, 4, 5, 1, 3, 4, 3, 2]].reshape(*T.shape[1:3], 3, 3)
            F = np.zeros((len(X), 3))
            np.add.at(F, c, np.einsum("eqij,eqaj,eq->eai", t, g.dNdx, g.dV))
            through = F[held_nodes].sum(axis=0)
            rest = np.linalg.norm(np.delete(F, np.unique(M.facet_nodes(np.concatenate([where["root"], where["bore"]]))), axis=0))
            print("RS5", case, "through the root", through, "load", loads[case], "rest", rest)
            assert np.linalg.norm(through + np.array(loads[case])) < 0.03 * np.linalg.norm(loads[case])
            assert rest < 1e-9 * np.linalg.norm(loads[case]) * len(X)
        vm = lambda a: np.sqrt(0.5 * ((a[..., 0] - a[..., 1]) ** 2 + (a[..., 1] - a[..., 2]) ** 2 + (a[..., 2] - a[..., 0]) ** 2)  # noqa: E731
                               + 3 * (a[..., 3:] ** 2).sum(axis=-1)).max(axis=1)
        top, step, cell = T.extreme(vm)
        every = [vm(s.full_stress(k)) for k in loads]
        assert top == max(e.max() for e in every) and every[step][cell] == top
        assert np.array_equal(r.field("shape").steps, f[:4]) and r.field("shape").kind == "mode Hz"
        assert np.array_equal(r.field("buckling").steps, b.factors[:2]) and np.array_equal(r.field("response").read(3), held[3])
        assert np.array_equal(r.field("response").history([7])[:, 0], np.array(held)[:, 7])
        r.index(tmp_path / "part.xdmf", "part", ["response"])
        with pytest.raises(ValueError, match="different steps"):
            r.index(tmp_path / "all.xdmf", "part")


def test_rs6_the_largest_value(tmp_path: Path) -> None:
    a = RNG.normal(size=(5, 50_000, 6))
    a[2, 7] = np.nan
    a[4, 40_001, 3] = -99.0
    with ResultWriter(tmp_path / "e.h5", SAID) as w:
        w.steps("t", "time", "s")
        f = w.field("s", "part", (6,), "MPa", rows=50_000, steps="t")
        for k in range(5):
            f.append(float(k), a[k])
        w.field("nothing", "part", (), rows=3).append(0.0, np.full(3, np.nan))
    with ResultFile(tmp_path / "e.h5") as r:
        assert r.field("s").extreme() == (99.0, 4, 40_001)
        v, k, i = r.field("s").extreme(lambda q: q[:, 0] - q[:, 1])
        d = a[..., 0] - a[..., 1]
        assert v == np.nanmax(d) and d[k, i] == v
        assert r.field("nothing").extreme() == (-np.inf, -1, -1)


def test_rs7_what_is_refused(tmp_path: Path) -> None:
    m = box(2, 2, 2, 1.0, 1.0, 1.0, element="H8")
    with ResultWriter(tmp_path / "f.h5", SAID) as w:
        w.mesh("part", m.points, {"H8": m.cells})
        w.steps("t", "time", "s")
        f, g = (w.field(n, "node", (3,), mesh="part", steps="t") for n in ("u", "v"))
        f.append(0.0, m.points)
        for bad, text in ((lambda: g.append(0.1, m.points), "step 0 of 't'"), (lambda: g.append(0.0, m.points[:, :2]), "v: rows"),
                          (lambda: g.append(0.0, m.points[:5]), "5 of 27 rows"),
                          (lambda: f.append(np.nan, m.points), "finite"), (lambda: f.append(1.0, 1j * m.points), "complex"),
                          (lambda: w.field("u", "node", mesh="part"), "'u'"), (lambda: w.field("a/b", "node", mesh="part"), "slash"),
                          (lambda: w.field("w", "edge", mesh="part"), "edge"), (lambda: w.field("w", "node", mesh="b"), "no mesh 'b'"),
                          (lambda: w.field("w", "node", mesh="part", steps="x"), "'x'"), (lambda: w.field("w", "point", mesh="part"), "points"),
                          (lambda: w.field("w", "node", mesh="part", dtype=int), "real or complex"), (lambda: w.steps("q", "years"), "years"),
                          (lambda: w.mesh("part", m.points, {"H8": m.cells}), "'part'")):
            with pytest.raises(ValueError, match=text):
                bad()                                                                                          # type: ignore[no-untyped-call]
            assert f.d.shape[0] == 1 and g.d.shape[0] == 0                                          # nothing of a wrong step is kept
    with pytest.raises(ValueError, match="digest of the model"):
        Origin(model="", units={"length": "mm", "force": "N"})


def test_rs8_from_an_analysis_file(tmp_path: Path) -> None:
    from test_result_files import PLANE, SOLID, go
    from toporlogy.core.vtu import read_vtu
    metal = {**PLANE, "material": {"E": 210e3, "nu": 0.3, "yield": 40.0, "law": {"type": "j2", "hardening": 5000.0}}, "combinations": {},
             "history": {"loads": {"pull": {"ramp": 1.0}, "bend": {"hold": True}}, "step": 0.5, "report": {"half": 0.5, "all": 1.0}}}
    modes = {**SOLID, "material": {"E": 210e3, "nu": 0.3, "rho": 7.85e-9}, "modes": 3}
    for name, spec in (("plane", PLANE), ("solid", SOLID), ("metal", metal), ("modes", modes)):
        o, folder = go(spec, tmp_path / name, store=True, points=True)
        told, v = json.loads((folder / "results.json").read_text(encoding="utf-8")), read_vtu(folder / "fields.vtu")
        with np.load(folder / "points.npz") as q, ResultFile(folder / "results.h5") as r:
            assert r.check() == [] and r.origin.model == told["digests"]["file"] and r.origin.programs["code"] == told["made by"]["code"]
            u, s = r.field("displacement"), r.field("stress at the points")
            assert u.names == tuple(o.solution.names) and set(u.names) == set(told["cases"]) and u.unit == "mm" and s.unit == "N/mm^2"
            assert np.array_equal(r.mesh("part")[0], v.points) and r.origin.units["length"] == "mm"
            for k, case in enumerate(u.names):
                assert np.array_equal(u.read(k), v.point_data[f"{case} displacement"]) and np.array_equal(s.read(k), q[f"stress {case}"])
                assert np.array_equal(r.field("stress of the cells").read(k), v.cell_data[f"{case} stress of the cell"])
                if name == "metal":
                    assert np.array_equal(r.field("plastic strain at the points").read(k), q[f"plastic strain {case}"])
            assert name != "metal" or (u.steps.tolist() == [0.5, 1.0] and u.kind == "time s")
            if name == "modes":
                w = r.field("mode shape")
                assert np.array_equal(w.steps, o.frequencies) and np.array_equal(w.read(1), v.point_data["mode 2"]) and w.kind == "mode Hz"
                r.index(folder / "modes.xdmf", "part", ["mode shape"])
        print("RS8", name, "ok")
