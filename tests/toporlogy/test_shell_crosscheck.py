"""Layered shell against pyfe3d (S. G. P. Castro, BSD-3), a finite element code written without this library.

Three problems without a closed form. The recorded answers of pyfe3d are in ``docs/olcumler/sd1_pyfe3d.json`` and are
compared in every run; with pyfe3d installed (extra ``oracle``) the marker ``pyfe3d`` computes them again
(docs/foundations/prereg/SD1_laminated_shell.md, LS12)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from toporlogy.core.laminate import Laminate
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh, parametric_surface

HAVE = importlib.util.find_spec("pyfe3d") is not None
RECORD = Path(__file__).resolve().parents[2] / "docs/olcumler/sd1_pyfe3d.json"
PLY = (25.0, 1.0, 0.25, 0.5, 0.5, 0.2)                                    # E1, E2, ν12, G12, G13, G23
PANEL = np.pi / 3                                                          # arc of a cylinder with R = 1


class Case:
    """One problem on one mesh: what is held, what is asked for."""

    def __init__(self, name: str, n: int) -> None:
        self.name, self.n = name, n
        if name == "panel":                                                # curved, unsymmetric, clamped at x = 0
            self.angles, self.h = [0.0, 45.0, -45.0, 90.0], 0.01
            y = lambda t: PANEL * t                                                                    # noqa: E731
            self.mesh = parametric_surface(lambda s, t: (1.2 * s, np.sin(y(t)), np.cos(y(t))), n, n,
                                           lambda s, t: (0 * s, np.sin(y(t)), np.cos(y(t))))
            held = self.mesh.node_sets["left"]
        elif name == "skew":                                               # cantilever, no symmetry at all
            self.angles, self.h = [30.0, -20.0, 75.0, 10.0], 0.05
            self.mesh = parametric_surface(lambda s, t: (2 * s + 0.6 * t, 1.0 * t, 0 * s), 2 * n, n)
            held = self.mesh.node_sets["left"]
        else:                                                              # clamped all round, uniform shear N_xy = 1
            self.angles, self.h = [45.0, -45.0, 0.0, 90.0], 0.02
            self.mesh = parametric_surface(lambda s, t: (s, t, 0 * s), n, n)
            held = np.unique(np.concatenate([self.mesh.node_sets[k] for k in ("left", "right", "bottom", "top")]))
        self.fixed = (6 * np.asarray(held)[:, None] + np.arange(6)).ravel()

    def shell(self, Ats: Any = None) -> LaminatedShell:
        E1, E2, nu, G12, G13, G23 = PLY
        ply = ElasticTensor.orthotropic(E1, E2, E2, G12, G13, G23, nu, nu, nu)
        s = LaminatedShell(self.mesh, LaminateSection(Laminate.from_angles(ply, self.angles, self.h / 4, rho=1.0)),
                           self.fixed)
        if Ats is not None:                                                # the shear stiffness of the other code
            (a44, a45), (_, a55) = np.asarray(Ats)
            s.C = s.C.copy()
            s.C[:, 6:, 6:] = [[a55, a45], [a45, a44]]
            s.KE = s.element_stiffness(s.C)
        return s

    def loads(self, shell: LaminatedShell) -> np.ndarray:
        return np.stack([shell.line_load(self.mesh.node_sets["right"], v) for v in np.eye(3)], axis=1)

    def ours(self, Ats: Any = None) -> np.ndarray:
        s = self.shell(Ats)
        if self.name == "panel":                                           # work of three edge loads
            F = self.loads(s)
            return np.asarray(np.einsum("ik,ik->k", F, s.solve(1.0, F).numpy()))
        return s.modes(5)[0] if self.name == "skew" else s.buckling(N=(0.0, 0.0, 1.0), k=3)[0]

    def theirs(self) -> tuple[np.ndarray, np.ndarray]:
        import scipy.sparse as sp
        import scipy.sparse.linalg as spl
        from pyfe3d import DOF, DOUBLE, INT, Quad4, Quad4Data, Quad4Probe
        from pyfe3d.shellprop_utils import laminated_plate
        m: ShellMesh = self.mesh
        prop = laminated_plate(stack=self.angles, plyt=self.h / 4, laminaprop=PLY, rho=1.0)
        data, probe, x = Quad4Data(), Quad4Probe(), np.ascontiguousarray(m.nodes).ravel()
        size = {"K": data.KC0_SPARSE_SIZE, "M": data.M_SPARSE_SIZE, "G": data.KG_SPARSE_SIZE}
        store = {k: (np.zeros(v * m.ne, INT), np.zeros(v * m.ne, INT), np.zeros(v * m.ne, DOUBLE)) for k, v in size.items()}
        for e, q in enumerate(m.facets):
            el = Quad4(probe)
            el.n1, el.n2, el.n3, el.n4 = (int(k) + 1 for k in q)
            el.c1, el.c2, el.c3, el.c4 = (DOF * int(k) for k in q)
            el.init_k_KC0, el.init_k_M, el.init_k_KG = (size[k] * e for k in "KMG")
            el.update_rotation_matrix(x, 1.0, 0.0, 0.0)
            el.update_probe_xe(x)
            el.update_KC0(*store["K"], prop)
            el.update_M(*store["M"], prop)
            ex, ey = np.array([el.r11, el.r21]), np.array([el.r12, el.r22])
            T = np.array([[0.0, 1.0], [1.0, 0.0]])
            el.update_KG_given_stress(ex @ T @ ex, ey @ T @ ey, ex @ T @ ey, *store["G"])
        n = DOF * m.nn
        free = np.setdiff1d(np.arange(n), self.fixed)
        K, M, G = (sp.coo_matrix((v, (r, c)), (n, n)).tocsc()[free][:, free] for r, c, v in (store[k] for k in "KMG"))
        Ats = np.asarray(prop.Ats)
        if self.name == "panel":
            F = self.loads(self.shell())[free]
            return np.asarray(np.einsum("ik,ik->k", F, spl.splu(K).solve(F))), Ats
        if self.name == "skew":
            return np.sqrt(np.sort(spl.eigsh(K, 5, M, sigma=0.0, which="LM")[0])), Ats
        mu = np.sort(spl.eigsh(-G, 6, K, which="LA")[0])[::-1]
        return 1.0 / mu[:3], Ats


CASES = [("panel", 48), ("skew", 24), ("shear", 24)]


@pytest.mark.parametrize("name, n", CASES, ids=[c[0] for c in CASES])
def test_ls12_same_answers_as_an_independent_code(name: str, n: int) -> None:
    rec = json.loads(RECORD.read_text(encoding="utf-8"))["cases"][name]
    assert rec["n"] == n
    c, ref = Case(name, n), np.array(rec["answer"])
    own, same = c.ours() / ref - 1, c.ours(rec["Ats"]) / ref - 1
    print(f"LS12 {name}: own shear stiffness {np.round(own, 5)}, theirs {np.round(same, 5)}")
    assert np.abs(same).max() <= 0.005 and np.abs(own).max() <= 0.015


@pytest.mark.pyfe3d
@pytest.mark.skipif(not HAVE, reason="pyfe3d is not installed (extra oracle)")
@pytest.mark.parametrize("name, n", CASES, ids=[c[0] for c in CASES])
def test_ls12_live_the_record_is_what_the_code_gives(name: str, n: int) -> None:
    rec = json.loads(RECORD.read_text(encoding="utf-8"))["cases"][name]
    answer, Ats = Case(name, n).theirs()
    assert np.abs(answer / np.array(rec["answer"]) - 1).max() <= 1e-6 and np.allclose(Ats, rec["Ats"], rtol=1e-9)


@pytest.mark.pyfe3d
@pytest.mark.skipif(not HAVE, reason="pyfe3d is not installed (extra oracle)")
@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [0, 90], [0, 45, -45, 90], [30, 50, -20]], ids=str)
def test_ls12_live_section(angles: list[float]) -> None:
    """A, B, D of any laminate; the transverse shear stiffness where both derivations agree (cross-ply)."""
    from pyfe3d.shellprop_utils import laminated_plate
    E1, E2, nu, G12, G13, G23 = PLY
    s = LaminateSection(Laminate.from_angles(ElasticTensor.orthotropic(E1, E2, E2, G12, G13, G23, nu, nu, nu), angles,
                                             1.0 / len(angles)))
    p = laminated_plate(stack=[float(a) for a in angles], plyt=1.0 / len(angles), laminaprop=PLY)
    for ours, theirs in ((s.A, p.A), (s.B, p.B), (s.D, p.D)):
        assert np.abs(ours - np.asarray(theirs)).max() <= 1e-13 * np.abs(s.A).max()
    if set(angles) <= {0, 90}:
        assert np.abs(s.shear_stiffness[::-1, ::-1] - np.asarray(p.Ats)).max() <= 1e-13


if __name__ == "__main__":                                                 # writes the record (needs pyfe3d)
    out: dict[str, Any] = {"code": "pyfe3d 0.12.3 (BSD-3-Clause), element Quad4", "units": "E2 = 1, R or side = 1",
                           "answers": {"panel": "work of the unit edge loads along x, y, z",
                                       "skew": "five lowest circular frequencies",
                                       "shear": "three lowest buckling factors of N_xy = 1"}, "cases": {}}
    for name_, n_ in CASES:
        ans, ats = Case(name_, n_).theirs()
        out["cases"][name_] = {"n": n_, "answer": ans.tolist(), "Ats": ats.tolist()}
    RECORD.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("wrote", RECORD)
