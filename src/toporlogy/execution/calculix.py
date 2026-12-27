"""The same part in CalculiX (``docs/foundations/prereg/FD_V03_other_program.md``).

CalculiX CrunchiX (``ccx``) is the finite element program of G. Dhondt and K. Wittig, under the GPL. It is not a part of
this library and nothing of it is copied: it is started as a program (Debian and Ubuntu: ``apt-get install
calculix-ccx``; the environment variable ``CCX`` may name another file) and reads and writes text files. Without it
:class:`~toporlogy.execution.independent_codes.NotAvailable` is raised: nothing was calculated, so nothing was verified.

:func:`hand_over` writes one load case of an :class:`~toporlogy.fem.mesh.model.ElasticModel` as an input file,
:func:`run_calculix` lets the program solve it and reads displacements, nodal forces, stresses and, if asked for,
natural frequencies. What is the other program's own work and what is not:

* its own: stiffness, mass, assembly, solution, stresses; the integrals of an even pressure, of weight and rotation;
* temperature: the values at the nodes are handed over, the rest is its own;
* other loads (a force on a face, a varying pressure, …) are handed over as forces at the nodes, so an error in
  them would not be found;
* supports, rigid faces and ties are handed over as equations between unknowns, which the program applies.

**Plane stress.** Its cells for it are solids with one layer that are free of stress across the plane in the mean only,
so they feel the thickness: with a tenth of the size of a part the displacements were 0.2 % off on every mesh. Therefore
a part in plane stress goes over in plane strain, with the constants E (1 + 2ν) / (1 + ν)² and ν / (1 + ν) and no
expansion across the plane, which gives the same stresses in the plane. ``own_plane_stress`` takes its own cells.

**Integration points.** It has one in T3 and T4, three in T6, four in T10 and Q4, eight in H8, for everything. That is
enough for the stiffness of a straight cell, but not for a curved one, for the mass and for the centrifugal load.
:func:`with_its_points` gives our model with the same points; with it the two programs agree in all printed digits.

:attr:`OtherRun.shared` lists what was handed over in finished form. Not possible: elastic foundations, bodies at
points, contact, tightened bolts, Q9 cells, plane parts with their own matrix of elasticity.
"""
from __future__ import annotations

import copy
import os
import re
import shutil
import subprocess
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from toporlogy.core.digest import file_digest
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.constraints import Reduction
from toporlogy.fem.mesh.directions import turned_stiffness, turned_strain
from toporlogy.fem.mesh.files import side_numbers, write_mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
from toporlogy.fem.mesh.problem import ElasticProblem

__all__ = ["CELLS", "OtherRun", "calculix_program", "cell_means", "hand_over", "read_tables", "run_calculix",
           "with_its_points"]

CELLS = {("T3", "stress"): "CPS3", ("T3", "strain"): "CPE3", ("T3", "axisymmetric"): "CAX3",
         ("T6", "stress"): "CPS6", ("T6", "strain"): "CPE6", ("T6", "axisymmetric"): "CAX6",
         ("Q4", "stress"): "CPS4", ("Q4", "strain"): "CPE4", ("Q4", "axisymmetric"): "CAX4",
         ("T4", "solid"): "C3D4", ("T10", "solid"): "C3D10", ("H8", "solid"): "C3D8"}
"""Its element for each cell."""


@dataclass
class OtherRun:
    """The answer of another program for one load case, in the order of our nodes and cells. ``displacement`` (n, dim),
    ``nodal_force`` (n, dim) loads and reactions, ``cell_stress`` (cells, k) mean over its points (Voigt, as our full
    stress: four in plane strain),
    ``frequencies``, ``factors`` of buckling; ``shared``: what was handed over in finished form; ``files``: name →
    digest."""

    program: str
    version: str
    case: str
    cell: str
    folder: Path
    displacement: np.ndarray | None = None
    nodal_force: np.ndarray | None = None
    cell_stress: np.ndarray | None = None
    frequencies: np.ndarray | None = None
    factors: np.ndarray | None = None
    shared: tuple[str, ...] = ()
    files: dict[str, str] = field(default_factory=dict)


def calculix_program() -> str:
    """Path of ``ccx``; :class:`NotAvailable` without it."""
    named = os.environ.get("CCX")
    found = shutil.which(named or "ccx")
    if found is None:
        raise NotAvailable(f"CalculiX is not installed (no program {named or 'ccx'!r})")
    return found


def _number(v: float) -> str:
    """At most 20 characters: the program reads no more."""
    return f"{float(v):.12e}"


def _lines(words: Iterable[str], n: int) -> list[str]:
    w = list(words)
    return [", ".join(w[i:i + n]) for i in range(0, len(w), n)]


def _set(name: str, kind: str, ids: np.ndarray) -> list[str]:
    return [f"*{kind}, {kind}={name}", *_lines([str(i + 1) for i in np.asarray(ids).tolist()], 12)]


def _material(m: ElasticModel, i: int, as_strain: bool) -> list[str]:
    a, turned = m.materials[i], None
    out = [f"*MATERIAL, NAME=MAT{i}"]
    if a.D is None:
        E, nu = a.E, a.nu
        if as_strain:                                                                                  # module notes
            E, nu = E * (1.0 + 2.0 * nu) / (1.0 + nu) ** 2, nu / (1.0 + nu)
        out += ["*ELASTIC", f"{_number(E)}, {_number(nu)}"]
    elif m.dim == 3:
        D = np.asarray(a.D, float)
        if m.axes is not None:
            frames = m.axes[m.material_of == i]
            if np.ptp(frames, axis=0).max() > 1e-9:
                raise NotAvailable("a material whose directions change from cell to cell is not handed over")
            D, turned = turned_stiffness(D, frames[0]), turned_strain(a.expansion(3, m.plane), frames[0])
        D = D[np.ix_([0, 1, 2, 5, 4, 3], [0, 1, 2, 5, 4, 3])]                                   # its order: 12, 13, 23
        upper = [_number(D[r, c]) for c in range(6) for r in range(c + 1)]
        out += ["*ELASTIC, TYPE=ANISO", *_lines(upper, 8)]
    else:
        raise NotAvailable("CalculiX takes no reduced matrix of elasticity for a plane part")
    if a.rho:
        out += ["*DENSITY", _number(a.rho)]
    if np.any(a.alpha) and turned is not None:                                      # its shear strains are half of ours
        out += ["*EXPANSION, ZERO=0., TYPE=ANISO", ", ".join(_number(x) for x in turned[[0, 1, 2, 5, 4, 3]]
                                                             * [1.0, 1.0, 1.0, 0.5, 0.5, 0.5])]
    elif np.any(a.alpha):
        v = np.asarray(a.alpha, float)
        if m.dim == 2 and not m.around and (as_strain or v.ndim):
            v = np.append(a.expansion(2, m.plane)[:2], 0.0)                                       # what the plane feels
        v = np.broadcast_to(v, (3,))
        out += ["*EXPANSION, ZERO=0., TYPE=ORTHO", ", ".join(_number(x) for x in v)]
    return out


def _conditions(m: ElasticModel, red: Reduction) -> tuple[list[str], list[str], int, bool]:
    """(lines for nodes, lines of conditions, number of nodes with those for the other unknowns, any equation)."""
    T, u0 = red.T.tocsr(), np.asarray(red.u0).reshape(m.n_total, -1)[:, 0]
    N = m.mesh.n_nodes + (m.n_total - m.n)
    where = "".join(", 0.0" for _ in range(m.dim))

    def at(j: int) -> str:
        return f"{j // m.dim + 1}, {j % m.dim + 1}" if j < m.n else f"{m.mesh.n_nodes + 1 + j - m.n}, 1"
    nodes = [f"{m.mesh.n_nodes + 1 + k}{where}" for k in range(m.n_total - m.n)]
    held, equations = [], []
    for s in np.asarray(red.slaves).tolist():
        lo, hi = T.indptr[s], T.indptr[s + 1]
        if lo == hi:
            node, c = at(s).split(", ")
            held.append(f"{node}, {c}, {c}, {_number(u0[s])}")
            continue
        terms = [f"{at(s)}, {_number(1.0)}"]
        k = np.asarray(red.masters)[T.indices[lo:hi]].tolist()
        terms += [f"{at(j)}, {_number(-v)}" for j, v in zip(k, T.data[lo:hi], strict=True) if v != 0.0]
        if u0[s] != 0.0:                                                # no right-hand side there: one more node for it
            N += 1
            nodes.append(f"{N}{where}")
            held.append(f"{N}, 1, 1, {_number(u0[s])}")
            terms.append(f"{N}, 1, {_number(-1.0)}")
        equations += ["*EQUATION", str(len(terms)), *_lines(terms, 4)]
    lines = [*equations, *(["*BOUNDARY", *held] if held else [])]
    return (["*NODE", *nodes] if nodes else []), lines, N, bool(equations)


def _loads(m: ElasticModel, case: str) -> tuple[list[str], list[str], bool]:
    """(lines of the step, what was handed over in finished form, a temperature)."""
    out: list[str] = []
    shared: list[str] = []
    rest = np.zeros(m.n_total)
    side = side_numbers(m.mesh)
    known = {id(a.vector): a for a in m.acts if a.vector is not None and a.case == case}
    for v in m.cases.get(case, []):
        a = known.get(id(v))
        if a is not None and a.kind == "pressure" and a.facets is not None and np.ndim(a.value) == 0 \
                and not callable(a.value):
            out += ["*DLOAD", *(f"{c + 1}, P{side[f]}, {_number(a.value)}" for c, f in a.facets.tolist())]
        elif a is not None and a.kind == "gravity":
            g = np.append(a.value, np.zeros(3 - m.dim))
            size = float(np.linalg.norm(g))
            if size > 0.0:
                out += ["*DLOAD", f"EVERY, GRAV, {_number(size)}, " + ", ".join(_number(x) for x in g / size)]
        elif a is not None and a.kind == "spin":
            w, p, e = a.value
            p = np.append(p, np.zeros(3 - m.dim))
            e = np.array([0.0, 0.0, 1.0]) if e is None else np.append(e, np.zeros(3 - m.dim))
            out += ["*DLOAD", f"EVERY, CENTRIF, {_number(w * w)}, " + ", ".join(_number(x) for x in (*p, *e))]
        else:
            rest[:len(v)] += v
            shared.append(f"{a.kind if a is not None else 'load at a point'} as forces at the nodes")
    on = np.flatnonzero(rest)
    if len(on):
        out.append("*CLOAD")
        out += [f"{j // m.dim + 1}, {j % m.dim + 1}, {_number(rest[j])}" if j < m.n else
                f"{m.mesh.n_nodes + 1 + j - m.n}, 1, {_number(rest[j])}" for j in on.tolist()]
    warm = m.thermal.get(case)
    if warm is not None and warm.ndim == 2:
        raise NotAvailable("an expansion that depends on the temperature, in several materials, is not handed over yet")
    if warm is not None:
        out += ["*TEMPERATURE", *(f"{i + 1}, {_number(t)}" for i, t in enumerate(warm.tolist()))]
        shared.append("temperatures of the nodes")
    return out, list(dict.fromkeys(shared)), warm is not None


def _plane(m: ElasticModel, own: bool) -> str:
    return "solid" if m.dim == 3 else "strain" if m.plane == "stress" and not own else m.plane


def hand_over(m: ElasticModel, folder: str | Path, case: str = "load", modes: int = 0, name: str = "job",
              own_plane_stress: bool = False, buckling: int = 0, held: str | None = None
              ) -> tuple[Path, tuple[str, ...]]:
    """Write the load ``case`` (or, with ``modes``, the search for that many natural frequencies, and with ``buckling``
    that for the smallest factors of the case) as an input file. ``held``: a case that acts already in one of the two
    searches; the program then takes the stiffness of the part as this case has changed it, by about stress over
    Young's modulus, which ours leaves out. Returns its path and what was handed over in finished form."""
    plane = _plane(m, own_plane_stress)
    as_strain = plane != m.plane and m.dim == 2
    cell = CELLS.get((m.mesh.element, plane))
    if cell is None:
        raise NotAvailable(f"CalculiX has no element like {m.mesh.element}" + (
            "; with solve.dilatation: full the cells are such that it knows" if m.mesh.ref.bubble else ""))
    if m.factor is not None:
        raise NotAvailable("a stiffness that depends on the temperature is not handed over yet")
    if m.springs_K or m.inner:
        raise NotAvailable("springs are not handed over")
    if m.contacts:
        raise NotAvailable("faces that touch are not handed over")
    if m.point_mass:
        raise NotAvailable("bodies at points are not handed over")
    if any(m._is_bolt(k) for k in m.points):
        raise NotAvailable("tightened bolts are not handed over")
    bare = replace(m.mesh, facet_sets={}, node_sets={}, regions={f"PART{i}": i for i in range(len(m.materials))},
                   cell_tags=m.material_of.astype(np.int64))
    p = write_mesh(Path(folder) / f"{name}.inp", bare)
    text = [re.sub(r"TYPE=C[A-Z0-9]+", f"TYPE={cell}", p.read_text(encoding="utf-8")).rstrip("\n")]
    extra, fixed, last, equations = _conditions(m, m.reduce([case]))
    text += extra
    text += [f"*ELSET, ELSET=EVERY, GENERATE\n1, {m.mesh.n_cells}", f"*NSET, NSET=NALL, GENERATE\n1, {m.mesh.n_nodes}",
             f"*NSET, NSET=ALSO, GENERATE\n1, {last}"]
    for i in np.unique(m.material_of).tolist():
        text += _material(m, i, as_strain)
        text.append(f"*SOLID SECTION, ELSET=PART{i}, MATERIAL=MAT{i}")
        if m.dim == 2 and not m.around:
            text.append(_number(m.thickness))
    text += fixed
    shared = ["equations of rigid faces, ties and oblique supports"] if equations else []
    shared += ["constants that turn plane stress into plane strain"] if as_strain else []
    if modes or buckling:
        first = ([], [], False) if held is None else _loads(m, held)
        grow = _loads(m, case) if buckling else ([], [], False)
        shared += dict.fromkeys([*first[1], *grow[1]])
        if first[2] or grow[2]:
            text += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", "ALSO, 0."]
        if held is not None:
            text += ["*STEP", "*STATIC", *first[0], "*END STEP"]
        text.append("*STEP" if held is None else "*STEP, PERTURBATION")
        text += ["*BUCKLE", f"{int(buckling)}, 1.e-10", *grow[0], "*END STEP"] if buckling else [
            "*FREQUENCY", str(int(modes)), "*NODE PRINT, NSET=NALL, TOTALS=ONLY", "RF", "*END STEP"]
    else:
        loads, more, warm = _loads(m, case)
        shared += more
        if warm:
            text += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", "ALSO, 0."]
        text += ["*STEP", "*STATIC", *loads, "*NODE PRINT, NSET=NALL", "U, RF", "*EL PRINT, ELSET=EVERY", "S",
                 "*END STEP"]
    p.write_text("\n".join(text) + "\n", encoding="utf-8")
    return p, tuple(shared)


def read_tables(text: str) -> dict[str, np.ndarray]:
    """The tables of a ``.dat`` file: title → (rows, columns), the last one of each title."""
    out: dict[str, list[list[float]]] = {}
    title = ""
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        try:
            row = [float(x) for x in s.split()]
        except ValueError:
            title = re.sub(r"\s+and time\s+\S+$", "", re.sub(r"\s+", " ", s))
            out[title] = []
            continue
        out.setdefault(title, []).append(row)
    return {k: np.array(v) for k, v in out.items() if v}


def run_calculix(m: ElasticModel, folder: str | Path, case: str = "load", modes: int = 0, timeout: float = 3600.0,
                 threads: int = 1, edit: Callable[[str], str] | None = None, own_plane_stress: bool = False,
                 buckling: int = 0, held: str | None = None) -> OtherRun:
    """Hand the ``case`` over, let CalculiX solve it and read its tables (seven digits). The input file and all that the
    program wrote stay in ``folder``. ``edit``: changes the text of the input file before the program reads it."""
    program = calculix_program()
    where = Path(folder)
    where.mkdir(parents=True, exist_ok=True)
    p, shared = hand_over(m, where, case, modes, own_plane_stress=own_plane_stress, buckling=buckling, held=held)
    if edit is not None:
        p.write_text(edit(p.read_text(encoding="utf-8")), encoding="utf-8")
    env = {"OMP_NUM_THREADS": str(threads), "PATH": os.environ.get("PATH", "/usr/bin:/bin")}
    try:
        r = subprocess.run([program, "-i", p.stem], cwd=where, capture_output=True, text=True,  # noqa: S603, no shell
                           timeout=timeout, env=env, check=False)
    except subprocess.TimeoutExpired:
        raise NotAvailable(f"CalculiX did not finish within {timeout:g} s") from None
    (where / "ccx.log").write_text(r.stdout + r.stderr, encoding="utf-8")
    dat = p.with_suffix(".dat")
    if r.returncode or "*ERROR" in r.stdout or not dat.exists():
        said = " ".join(re.findall(r"\*ERROR.*(?:\n.*){0,3}", r.stdout)[:1] or [r.stdout[-300:]])
        raise NotAvailable("CalculiX gave no result: " + re.sub(r"\s+", " ", said))
    seen = re.search(r"Version\s+([\w.]+)", r.stdout)
    cell = CELLS[m.mesh.element, _plane(m, own_plane_stress)]
    out = OtherRun("CalculiX", seen.group(1) if seen else "?", case, cell, where, shared=shared)
    table = read_tables(dat.read_text(encoding="utf-8"))
    if buckling:
        out.factors = next(t for k, t in table.items() if k == "FACTOR")[:, 1]
    elif modes:
        out.frequencies = _frequencies(table, modes)
    else:
        out.displacement = _by_number(table, "displacements", m.mesh.n_nodes)[:, :m.dim]
        out.nodal_force = _by_number(table, "forces", m.mesh.n_nodes)[:, :m.dim] * (180.0 if m.around else 1.0)    # 2°
        s = next(v for k, v in table.items() if k.startswith("stresses"))
        cells = s[:, 0].astype(int) - 1
        n = np.bincount(cells, minlength=m.mesh.n_cells)
        mean = np.stack([np.bincount(cells, s[:, 2 + k], m.mesh.n_cells) for k in range(6)], axis=1) / n[:, None]
        pick = [0, 1, 2, 5, 4, 3] if m.dim == 3 else [0, 1, 3] if m.plane == "stress" else [0, 1, 2, 3]
        out.cell_stress = mean[:, pick]
    out.files = {f.name: file_digest(f) for f in sorted(where.iterdir()) if f.is_file()}
    return out


def _by_number(table: Mapping[str, np.ndarray], start: str, n: int) -> np.ndarray:
    v = next(t for k, t in table.items() if k.startswith(start))
    out = np.zeros((n, 3))
    out[v[:, 0].astype(int) - 1] = v[:, 1:4]
    return out


def _frequencies(table: Mapping[str, np.ndarray], n: int) -> np.ndarray:
    v = next(t for t in table.values() if t.ndim == 2 and t.shape[1] == 5 and len(t) >= n)
    return np.asarray(v[:n, 3])


def _degree(m: ElasticModel) -> int:
    """Of the rule with its integration points."""
    return 1 if m.mesh.element in ("T3", "T4") else 2


def with_its_points(m: ElasticModel) -> ElasticModel:
    """``m`` with the integration points that its cells have: for stiffness, mass, weight, rotation and the pressure on
    faces of T10 (module notes)."""
    t, d = copy.copy(m), _degree(m)
    t.problem = ElasticProblem(m.mesh, m.problem.D, m.thickness, d, around=m.around)
    t.mass_degree = d
    t.forget()
    known = {id(a.vector): a for a in m.acts if a.vector is not None}

    def again(v: np.ndarray) -> np.ndarray:
        a = known.get(id(v))
        if a is not None and a.kind in ("gravity", "spin"):
            return t.body_load(a.kind, a.value)
        if a is not None and a.kind == "pressure" and a.facets is not None and m.mesh.element == "T10" \
                and not callable(a.value):
            return t.problem.pressure(a.facets, a.value, 2)
        return v
    t.cases = {c: [again(v) for v in vectors] for c, vectors in m.cases.items()}
    return t


def cell_means(solution: ModelSolution, case: str) -> np.ndarray:
    """(cells, k) mean of our stress over the points that its cells have, as :attr:`OtherRun.cell_stress`."""
    m = solution.model
    g = m.problem.at(kn.rule(m.mesh.ref.cell, _degree(m)))
    return np.asarray(solution.full_stress(case, geometry=g, cells=np.arange(m.mesh.n_cells)).mean(axis=1))
