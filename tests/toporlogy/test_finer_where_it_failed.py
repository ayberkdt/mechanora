"""A mesh that fails somewhere is tried again with finer cells there (docs/foundations/prereg/GP_G7f_finer_where_it_failed.md,
AG1 to AG6)."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
from _cad_samples import box, cad_test, here, rod

from toporlogy.fem.mesh.cad import FailedAt
from toporlogy.fem.mesh.planar import MeshingError

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def K():
    here("gmsh")
    from toporlogy.cad.kernel import occ
    return occ()


def crescent(K, wall: float):
    """A ring of the outer radius 10 whose bore of radius 9 lies so far off its middle that ``wall`` is left at one place,
    in the middle of an edge of twelve that would go round it."""
    from toporlogy.cad.model import cad_part
    off, turn = 1.0 - wall, math.radians(15.0)
    bore = rod(K, 9.0, 7.0, (off * math.cos(turn), off * math.sin(turn), -1.0))
    return cad_part(K.BRepAlgoAPI_Cut(rod(K, 10.0, 5.0, (0.0, 0.0, 0.0)), bore).Shape(), "crescent")


def volume_of(mesh) -> float:
    from toporlogy.fem.mesh import kernels as kn
    from toporlogy.fem.mesh.quadrature import rule
    return float(kn.geometry(mesh.ref, mesh.cell_points(), rule(mesh.ref.cell, 2 * mesh.ref.degree)).dV.sum())


# ------------------------------------------------------------------------------------------------- AG1
@cad_test
@pytest.mark.parametrize("wall", [0.02, 0.005])
def test_ag1_a_wall_thinner_than_the_bow_of_an_edge(K, wall):
    from toporlogy.workflow.meshing import mesh_part
    p = crescent(K, wall)
    with pytest.raises(FailedAt) as said:
        mesh_part(p, 4.0, again=0)
    at = said.value.place
    pm = mesh_part(p, 4.0)
    own = math.pi * (100.0 - 81.0) * 5.0
    X = pm.mesh.points
    L = np.linalg.norm(X[pm.mesh.cells[:, 1]] - X[pm.mesh.cells[:, 0]], axis=1)
    thick = X[pm.mesh.cells[:, :4]].mean(axis=1)[:, :2] @ np.array([math.cos(math.radians(15.0)), math.sin(math.radians(15.0))]) < -8.0
    print("AG1", wall, "failed at", at, "then", [str(q) for q in pm.plan], len(pm.mesh.cells), "cells, volume", volume_of(pm.mesh) / own - 1,
          "edges where it is thick", np.median(L[thick]), "all", np.median(L))
    turn = math.degrees(math.atan2(at[1], at[0]))
    assert abs(np.hypot(at[0], at[1]) - 9.9) < 0.3 and abs(turn - 15.0) < 60.0                          # where it is thin
    assert pm.plan and all("larger ones failed" in q.why for q in pm.plan)
    assert abs(volume_of(pm.mesh) / own - 1) < 0.02 and np.median(L[thick]) > 1.0


# ------------------------------------------------------------------------------------------------- AG2
@cad_test
def test_ag2_a_face_that_is_mostly_a_hole(K):
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import mesh_part
    p = cad_part(K.BRepAlgoAPI_Cut(box(K, 10.0, 10.0, 3.0), rod(K, 4.8, 5.0, (5.0, 5.0, -1.0))).Shape(), "frame")
    with pytest.raises(FailedAt) as said:
        mesh_part(p, 5.0, "T4", again=0)
    pm = mesh_part(p, 5.0, "T4")
    own = 300.0 - math.pi * 4.8 ** 2 * 3.0
    print("AG2", said.value, "face", said.value.face, "then", [str(q) for q in pm.plan], volume_of(pm.mesh) / own - 1)
    assert said.value.face is not None and pm.plan and all("another area" in q.why for q in pm.plan)
    assert abs(volume_of(pm.mesh) / own - 1) < 0.065                             # what cad_mesh allows straight edges


# ------------------------------------------------------------------------------------------------- AG3
@cad_test
def test_ag3_what_was_a_mesh_before_is_the_same_one(K):
    from toporlogy.workflow.meshing import mesh_part
    p = crescent(K, 1.0)
    a, b = mesh_part(p, 3.0, again=0), mesh_part(p, 3.0)
    assert not b.plan and np.array_equal(a.mesh.points, b.mesh.points) and np.array_equal(a.mesh.cells, b.mesh.cells)


# ------------------------------------------------------------------------------------------------- AG4
@cad_test
def test_ag4_the_number_of_tries_ends(K, monkeypatch):
    from toporlogy.workflow import meshing
    asked = []

    def never(*a, **k):
        asked.append([h for _, h in k["around"]])
        raise FailedAt("no", np.array([1.0, 2.0, 3.0]))
    monkeypatch.setattr(meshing, "cad_mesh", never)
    with pytest.raises(FailedAt, match="no"):
        meshing.mesh_part(crescent(K, 1.0), 4.0, again=3)
    assert [len(v) for v in asked] == [0, 1, 2, 3] and asked[-1] == [1.0, 0.25, 0.0625]
    assert issubclass(FailedAt, MeshingError)


# ------------------------------------------------------------------------------------------------- AG5
def test_ag5_parts_of_others_that_were_no_mesh():
    d = json.loads((ROOT / "docs" / "geometry_program" / "meshed_again.json").read_text(encoding="utf-8"))
    corpus = json.loads((ROOT / "docs" / "geometry_program" / "corpus.json").read_text(encoding="utf-8"))["files"]
    assert set(d["files"]) == {k for k, v in corpus.items() if v["outcome"] == "not meshed"}
    good = {e: {k for k, v in d["files"].items() if v[e]["outcome"] == "meshed"} for e in ("T4", "T10")}
    at_once = {e: {k for k in good[e] if d["files"][k][e]["finer"] == 0} for e in good}
    off = {e: max(abs(d["files"][k][e]["volume"]) for k in good[e]) for e in good}
    print("AG5", len(d["files"]), {e: (len(at_once[e]), len(good[e])) for e in good}, off, {k: v["T10"]["why"] for k, v in d["files"].items() if k not in good["T10"]})
    assert all(len(good[e]) >= 15 for e in good) and max(off.values()) < 0.05
    assert all(v[e]["why"] for v in d["files"].values() for e in good if v[e]["outcome"] != "meshed")


# ------------------------------------------------------------------------------------------------- AG6
@cad_test
def test_ag6_a_face_is_the_same_one_although_its_area_was_counted_badly(K, tmp_path):
    """gmsh gave 1.3808 mm² for a cut spline face of 1.4010 mm² on the bridge of GP_G10d, at the same place."""
    from dataclasses import replace

    from toporlogy.cad.files import write_cad
    from toporlogy.cad.model import cad_part
    from toporlogy.fem.mesh.cad import cad_mesh, cad_solid
    from toporlogy.workflow.meshing import _same_faces
    p = cad_part(box(K, 30.0, 20.0, 10.0), "block")
    solid = cad_solid(write_cad(p, tmp_path / "block.brep"))

    def told(i: int, **k):
        return replace(solid, faces=tuple(replace(f, **k) if n == i else f for n, f in enumerate(solid.faces)))
    a, c = solid.faces[2].area, solid.faces[2].centre
    _same_faces(p, solid)
    _same_faces(p, told(2, area=0.985 * a, centre=(c[0] + 0.01, c[1], c[2])))
    other = list(solid.faces)
    other[2], other[3] = other[3], other[2]
    for wrong in (told(2, area=0.985 * a, centre=(c[0] + 0.1, c[1], c[2])), told(2, area=0.85 * a), replace(solid, faces=tuple(other))):
        with pytest.raises(RuntimeError, match="counts the faces in another order"):
            _same_faces(p, wrong)
    # areas of the caller are used where they can be those of the same face
    with pytest.raises(FailedAt, match="an area of"):
        cad_mesh(tmp_path / "block.brep", 5.0, areas=[1.05 * q.area for q in p.faces])
    for asked in ([1.5 * q.area for q in p.faces], [q.area for q in p.faces[:-1]]):       # another part, another number of faces
        _, said = cad_mesh(tmp_path / "block.brep", 5.0, areas=asked)
        assert [f.area for f in said.faces] == [f.area for f in solid.faces]
    print("AG6", a, c)
