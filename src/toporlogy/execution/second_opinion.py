"""A finished CAD part in other hands: Netgen reads the STEP file and makes a mesh of its own, NGSolve solves on it.

    o = SecondOpinion(part, {"root": ["root"], "bore": ["bore"]}, Elastic(E=71e3, nu=0.33, rho=2.8e-9), size=3.0)
    o.solve(("root",), {"pull": (("bore", (9000.0, 0.0, 0.0)),)})
    o.compliance["pull"], o.volume, o.frequencies(3), o.buckling("pull"), o.von_mises("pull", points)
    mesh, where, material_of = o.as_mesh()          # Netgen's mesh as ours: cells of ten nodes, facets of each region

Nothing but the file goes across: no mesh, no matrix, no load vector of this library. Faces are found again by the
place and the size that they have in both kernels, and a region that is not found is an error. The same model is solved
(linear, small motions, loads spread evenly over their faces), so agreement says that CAD file, mesh and solver are
right, not that the model is. ``as_mesh`` goes the other way: a mesh that this library did not make, for its own
solvers or for CalculiX (:mod:`toporlogy.execution.calculix`). Needs ngsolve and netgen:
:class:`~toporlogy.execution.independent_codes.NotAvailable` says when they are not there. Used by the demonstrators of
the geometry programme (GP_G17); checks: ``docs/foundations/prereg/GP_G17b_second_opinion.md``."""
from __future__ import annotations

import math
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad.files import write_cad
from toporlogy.cad.model import CadPart
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.fem.mesh.cad import straightened
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.reference import get

__all__ = ["SecondOpinion"]

Cases = Mapping[str, Sequence[tuple[str, Sequence[float]]]]


class SecondOpinion:
    """``regions``: {name: faces of the part, by number or name}. ``material``: one, or one for each solid. ``size``:
    of the tetrahedra; ``order`` of the displacements and of the curved sides."""

    def __init__(self, part: CadPart, regions: Mapping[str, Sequence[int | str]], material: Elastic | Sequence[Elastic],
                 size: float, order: int = 2, grading: float = 0.4) -> None:
        try:
            import netgen.occ as occ
            import ngsolve as ng
        except ImportError as e:
            raise NotAvailable("ngsolve and netgen are not installed") from e
        self.ng, self.part, self.order = ng, part, order
        with tempfile.TemporaryDirectory() as t:
            shape = occ.OCCGeometry(str(write_cad(part, Path(t) / "part.step"))).shape
        mats = [material] if isinstance(material, Elastic) else list(material)
        solids = list(shape.solids)
        if len(solids) != len(part.solids) or len(mats) not in (1, len(solids)):
            raise ValueError(f"{len(solids)} solids arrived of {len(part.solids)}, and there are {len(mats)} materials")
        if len(solids) > 1:
            shape = occ.Glue(solids)
        self.word = {name: f"r{i}" for i, name in enumerate(regions)}                    # names are read as patterns
        faces = list(shape.faces)
        centre = np.array([[f.center[i] for i in range(3)] for f in faces])
        area = np.array([f.mass for f in faces])
        span = float(np.linalg.norm(part.box[1] - part.box[0]))
        for f in faces:
            f.name = "free"
        for name, those in regions.items():
            for k in (q for w in those for q in ([w] if isinstance(w, int) else part.faces_called(w))):
                g = part.faces[k]
                d = np.linalg.norm(centre - np.asarray(g.centre), axis=1) + np.abs(area - g.area) / span
                i = int(d.argmin())
                if d[i] > 1e-4 * span:
                    raise ValueError(f"{name}: face {k} did not arrive; the nearest is {d[i]:.3g} away")
                faces[i].name = self.word[name]
        own = np.array([v.centre for v in part.solid_volumes])
        for s in shape.solids:
            s.name = f"m{int(np.linalg.norm(own - [s.center[i] for i in range(3)], axis=1).argmin())}"
        self.mesh = ng.Mesh(occ.OCCGeometry(shape).GenerateMesh(maxh=size, grading=grading))
        self.mesh.Curve(order)
        mats = mats * len(solids) if len(mats) == 1 else mats

        def of(value: Any) -> Any:
            return self.mesh.MaterialCF({f"m{i}": float(value(m)) for i, m in enumerate(mats)})
        self.lam = of(lambda m: m.E * m.nu / ((1 + m.nu) * (1 - 2 * m.nu)))
        self.mu, self.rho = of(lambda m: m.E / (2 * (1 + m.nu))), of(lambda m: m.rho)
        self.volume = float(ng.Integrate(ng.CoefficientFunction(1.0), self.mesh))
        self.mass = float(ng.Integrate(self.rho, self.mesh))
        self.moved = 0
        self.compliance: dict[str, float] = {}
        self.reaction: dict[str, dict[str, np.ndarray]] = {}
        self.states: dict[str, Any] = {}

    def _strain(self, w: Any) -> Any:
        return 0.5 * (self.ng.Grad(w) + self.ng.Grad(w).trans)

    def _stress(self, w: Any) -> Any:
        ng, e = self.ng, self._strain(w)
        return 2 * self.mu * e + self.lam * ng.Trace(e) * ng.Id(3)

    def solve(self, held: Sequence[str], cases: Cases, guided: Mapping[str, str] | None = None,
              moved: Mapping[str, Mapping[str, Sequence[float]]] | None = None) -> SecondOpinion:
        """``held``: regions that do not move; ``guided``: regions that do not move along some axes, such as "yz";
        ``cases``: total forces, spread evenly over their regions. ``moved``: {case: {region: way}}, regions of
        ``held`` that are moved in a case; ``reaction[case][region]`` is the force that it takes."""
        ng = self.ng
        stop = {a: "|".join(self.word[q] for q in (*held, *(k for k, v in (guided or {}).items() if a in v)))
                for a in "xyz"}
        self.V = ng.VectorH1(self.mesh, order=self.order, **{f"dirichlet{a}": v for a, v in stop.items() if v})
        u, v = self.V.TnT()
        self.a = ng.BilinearForm(self.V, symmetric=True)
        self.a += ng.InnerProduct(self._stress(u), self._strain(v)) * ng.dx
        self.a.Assemble()
        self.inverse = self.a.mat.Inverse(self.V.FreeDofs(), inverse="sparsecholesky")
        ways = dict(moved or {})
        for case in dict.fromkeys([*cases, *ways]):
            f = ng.LinearForm(self.V)
            for name, force in cases.get(case, ()):
                A = ng.Integrate(ng.CoefficientFunction(1.0), self.mesh,
                                 definedon=self.mesh.Boundaries(self.word[name]))
                t = ng.CoefficientFunction(tuple(float(q) / A for q in force))
                f += ng.InnerProduct(t, v) * ng.ds(self.word[name])
            f.Assemble()
            x = ng.GridFunction(self.V)
            for name, way in ways.get(case, {}).items():
                if name not in held:
                    raise ValueError(f"{name}: a region that is moved has to be one of those that are held")
                one = ng.GridFunction(self.V)
                one.Set(ng.CoefficientFunction(tuple(map(float, way))), definedon=self.mesh.Boundaries(self.word[name]))
                x.vec.data += one.vec
            x.vec.data += self.inverse * (f.vec - self.a.mat * x.vec).Evaluate()
            self.states[case], self.compliance[case] = x, float(ng.InnerProduct(f.vec, x.vec))
            left = (self.a.mat * x.vec - f.vec).Evaluate()
            self.reaction[case] = {}
            for name in ways.get(case, {}):
                rows = []
                for k in range(3):
                    unit = ng.GridFunction(self.V)
                    unit.Set(ng.CoefficientFunction(tuple(float(i == k) for i in range(3))),
                             definedon=self.mesh.Boundaries(self.word[name]))
                    rows.append(float(ng.InnerProduct(left, unit.vec)))
                self.reaction[case][name] = np.array(rows)
        return self

    @property
    def unknowns(self) -> int:
        return int(self.V.ndof)

    def as_mesh(self) -> tuple[Mesh, dict[str, np.ndarray], np.ndarray]:
        """The mesh of Netgen as cells of ten nodes; facets of every region, by Netgen's own marks; the material of each
        cell (number of the solid in the part). Netgen bends the sides without a look at the cells: those that are
        folded by it, in a thin wall or beside a small round corner, get straight ones, and ``moved`` says how many
        middle nodes left the surface for it."""
        n = self.mesh.ngmesh
        if self.order != 2:
            raise ValueError("cells of ten nodes need order 2")
        n.SecondOrder()                                          # puts the middle nodes on the surfaces of the CAD part
        X = np.array([[p[i] for i in range(3)] for p in n.Points()])
        solid = list(n.Elements3D())
        cells = np.array([[v.nr - 1 for v in e.points] for e in solid])
        ref = get("T10")
        ends = [next((i, j) for i in range(4) for j in range(i + 1, 4)                   # our order of the middle nodes
                     if np.allclose(ref.nodes[k], 0.5 * (ref.nodes[i] + ref.nodes[j]))) for k in range(4, 10)]
        c = cells[:, :4]
        a, b, d = (X[c[:, k]] - X[c[:, 0]] for k in (1, 2, 3))
        c = np.where((np.einsum("ei,ei->e", np.cross(a, b), d) > 0.0)[:, None], c, c[:, [0, 2, 1, 3]])
        rest, theirs = np.empty((len(c), 6), int), X[cells[:, 4:]]
        for k, (i, j) in enumerate(ends):
            middle = 0.5 * (X[c[:, i]] + X[c[:, j]])                     # theirs: the nearest to the middle of the side
            near = np.linalg.norm(theirs - middle[:, None], axis=2).argmin(axis=1)
            rest[:, k] = cells[np.arange(len(c)), 4 + near]
        cells = np.column_stack([c, rest])
        used = np.unique(cells)
        new = np.full(len(X), -1)
        new[used] = np.arange(len(used))
        bent = Mesh(X[used], new[cells], "T10")
        mesh = straightened(bent, rounds=12)
        self.moved = int((mesh.points != bent.points).any(axis=1).sum())
        mats = np.array([int(n.GetMaterial(e.index)[1:]) for e in solid])
        marks: dict[tuple[int, ...], str] = {}
        for t in n.Elements2D():
            marks[tuple(sorted(int(new[v.nr - 1]) for v in t.vertices[:3]))] = str(n.GetBCName(t.index - 1))
        skin = mesh.boundary_facets()
        corners = np.sort(mesh.facet_nodes(skin)[:, :3], axis=1)
        own = np.array([marks.get(tuple(q), "") for q in corners.tolist()])
        return mesh, {k: skin[own == w] for k, w in self.word.items()}, mats

    def _at(self, field: Any, points: np.ndarray, inside: np.ndarray | None) -> np.ndarray:
        out = np.full(len(points), np.nan)
        for i, X in enumerate(np.asarray(points, float)):
            for step in (0.0, 1e-6, 1e-4, 1e-3):                                # a point on the skin may lie outside
                q = X if inside is None else X + step * (inside[i] - X)
                try:
                    out[i] = float(np.linalg.norm(np.atleast_1d(field(self.mesh(*q)))))
                    break
                except Exception:                                              # noqa: BLE001, S112 - try further inside
                    continue
        return out

    def displacement(self, case: str, points: np.ndarray, inside: np.ndarray | None = None) -> np.ndarray:
        """Length of the displacement at places. ``inside``: a place in the material near each of them."""
        return self._at(self.states[case], points, inside)

    def von_mises(self, case: str, points: np.ndarray, inside: np.ndarray | None = None) -> np.ndarray:
        """Von Mises stress at places, from the cell that holds them (NaN where none does)."""
        ng, s = self.ng, self._stress(self.states[case])
        d = s - ng.Trace(s) / 3 * ng.Id(3)
        return self._at(ng.sqrt(1.5 * ng.InnerProduct(d, d)), points, inside)

    def frequencies(self, n: int = 3) -> np.ndarray:
        """The lowest natural frequencies in Hz (with the supports of :meth:`solve`)."""
        ng = self.ng
        u, v = self.V.TnT()
        m = ng.BilinearForm(self.V, symmetric=True)
        m += self.rho * ng.InnerProduct(u, v) * ng.dx
        m.Assemble()
        ev, _ = ng.solvers.PINVIT(self.a.mat, m.mat, self.inverse, num=n + 2, maxit=25, printrates=False)
        return np.sqrt(np.array([float(q) for q in ev])[:n]) / (2.0 * math.pi)

    def buckling(self, case: str, tries: int = 80, several: int = 6) -> float:
        """The lowest positive factor of a case, by iteration with the inverse of the stiffness on some vectors."""
        import scipy.linalg as sla
        ng = self.ng
        u, v = self.V.TnT()
        g = ng.BilinearForm(self.V, symmetric=True)
        g += -ng.InnerProduct(ng.Grad(u) * self._stress(self.states[case]), ng.Grad(v)) * ng.dx
        g.Assemble()
        start = self.states[case].vec
        rng = np.random.default_rng(1)
        X = [start.CreateVector() for _ in range(several)]
        for w in X:
            w.FV().NumPy()[:] = rng.normal(size=self.V.ndof)
        last, best = 0.0, 0.0
        for _ in range(tries):
            Y, Ay, Gy = [], [], []
            for w in X:
                r, z = start.CreateVector(), start.CreateVector()
                r.data = g.mat * w
                z.data = self.inverse * r
                Y.append(z)
            for y in Y:
                p, r = start.CreateVector(), start.CreateVector()
                p.data, r.data = self.a.mat * y, g.mat * y
                Ay.append(p)
                Gy.append(r)
            KA = np.array([[ng.InnerProduct(y, p) for p in Ay] for y in Y])
            KG = np.array([[ng.InnerProduct(y, r) for r in Gy] for y in Y])
            mu, C = sla.eigh(0.5 * (KG + KG.T), 0.5 * (KA + KA.T))
            for i in range(several):
                X[i][:] = 0.0
                for j in range(several):
                    X[i].data += float(C[j, i]) * Y[j]
            best = float(mu.max())
            if abs(best - last) < 1e-8 * abs(best):
                break
            last = best
        return 1.0 / best if best > 0.0 else math.inf
