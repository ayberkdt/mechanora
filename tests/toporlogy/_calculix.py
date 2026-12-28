"""Runs CalculiX CrunchiX (``ccx``, another team's finite element code, GPL) on a mesh of this library and reads its
printed tables. Used by tests that are skipped without the program (Debian / Ubuntu: ``apt-get install calculix-ccx``)."""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

from toporlogy.fem.mesh.files import write_mesh

CCX = shutil.which("ccx")


def deck(folder: Path, mesh, step: str, model: str = "", etype: str | None = None, name: str = "job") -> Path:
    """``mesh`` as an .inp file followed by the lines of ``model`` and ``step``; ``etype`` replaces the element type."""
    p = write_mesh(folder / f"{name}.inp", mesh)
    text = p.read_text()
    if etype:
        text = re.sub(r"TYPE=C[A-Z0-9]+", f"TYPE={etype}", text)
    every = f"*ELSET, ELSET=EVERY, GENERATE\n1, {mesh.n_cells}\n*NSET, NSET=NALL, GENERATE\n1, {mesh.n_nodes}\n"
    p.write_text(text + every + model.strip() + "\n" + step.strip() + "\n")
    return p


def run(p: Path, threads: int = 1) -> dict[str, np.ndarray]:
    """Tables of the .dat file: title → (rows, columns), last one of each title."""
    r = subprocess.run([CCX, "-i", p.stem], cwd=p.parent, capture_output=True, text=True, timeout=600,
                       env={"OMP_NUM_THREADS": str(threads), "PATH": "/usr/bin:/bin"})
    dat = p.with_suffix(".dat")
    if r.returncode or not dat.exists() or "*ERROR" in r.stdout:
        raise RuntimeError(r.stdout[-3000:] + r.stderr[-1000:])
    return tables(dat.read_text())


def tables(text: str) -> dict[str, np.ndarray]:
    out: dict[str, list[list[float]]] = {}
    title = ""
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        v = s.split()
        try:
            row = [float(x) for x in v]
        except ValueError:
            title = re.sub(r"\s+and time\s+\S+$", "", re.sub(r"\s+", " ", s))
            out[title] = []
            continue
        out.setdefault(title, []).append(row)
    return {k: np.array(v) for k, v in out.items() if v}


# ------------------------------------------------------------------------------------------------------ histories
def _scaled(lines: list[str], factor: float) -> list[str]:
    """The lines of loads or temperatures with their last number times ``factor``."""
    out = []
    for line in lines:
        if line.startswith("*") or "," not in line:
            out.append(line)
            continue
        *head, last = line.split(",")
        out.append(",".join([*head, f" {float(last) * factor:.12e}"]))
    return out


def with_history(text: str, factors, increments: int, large: bool = False, plastic=None, hyper: str | None = None) -> str:
    """A linear deck of :func:`toporlogy.execution.calculix.hand_over` as a history: one step for each of ``factors`` of its
    loads, in equal ``increments`` that the program may not change. ``plastic``: pairs (stress, plastic strain) for every
    material; ``hyper``: a card that takes the place of the elastic constants."""
    head, step = text.split("*STEP\n", 1)
    if hyper is not None:
        head = re.sub(r"\*ELASTIC[^\n]*\n[^*]*", hyper.rstrip("\n") + "\n", head)
    if plastic is not None:
        curve = "*PLASTIC\n" + "".join(f"{s:.12e}, {p:.12e}\n" for s, p in plastic)
        head = re.sub(r"(\*ELASTIC[^\n]*\n[^*]*)", lambda q: q.group(1) + curve, head)
    body = step.split("*END STEP")[0].splitlines()
    first = next(i for i, line in enumerate(body) if line.startswith("*NODE PRINT"))
    loads = [line for line in body[:first] if not line.startswith("*STATIC")]
    out = [head.rstrip("\n")]
    for f in factors:
        out += [f"*STEP, INC=100000{', NLGEOM' if large else ''}", "*STATIC, DIRECT", f"{1.0 / increments:.12e}, 1.",
                "*CONTROLS, PARAMETERS=FIELD", "1e-9, 1e-9, , , 1e-9, , , 1e-9", *_scaled(loads, f),
                f"*NODE PRINT, NSET=NALL, FREQUENCY={increments}", "U, RF",
                f"*EL PRINT, ELSET=EVERY, FREQUENCY={increments}", "S, PEEQ" if plastic is not None else "S", "*END STEP"]
    return "\n".join(out) + "\n"


def run_history(model, folder: Path, case: str, factors, increments: int, large: bool = False, plastic=None,
                hyper: str | None = None) -> list[dict[str, np.ndarray]]:
    """The load ``case`` of a model as a history (:func:`with_history`): for each of ``factors`` what CalculiX prints:
    ``displacement`` and ``force`` (nodes, 3), ``stress`` (cells, 6: xx, yy, zz, xy, xz, yz) and ``plastic`` (cells,), means
    over the points of the cells."""
    from toporlogy.execution.calculix import hand_over
    p, _ = hand_over(model, folder, case)
    p.write_text(with_history(p.read_text(), factors, increments, large, plastic, hyper))
    run(p)
    table = states(p.with_suffix(".dat").read_text())
    n, cells = model.mesh.n_nodes, model.mesh.n_cells

    def nodes(v: np.ndarray) -> np.ndarray:
        out = np.zeros((n, 3))
        out[v[:, 0].astype(int) - 1] = v[:, 1:4]
        return out

    def means(v: np.ndarray) -> np.ndarray:
        i = v[:, 0].astype(int) - 1
        k = np.bincount(i, minlength=cells)
        return np.stack([np.bincount(i, c, cells) for c in v[:, 2:].T], axis=1) / k[:, None]
    out = []
    for t in range(1, len(factors) + 1):
        now = {k.split(" ")[0]: v for k, v in table[float(t)].items()}
        out.append({"displacement": nodes(now["displacements"]), "force": nodes(now["forces"]) * (180.0 if model.around else 1.0),
                    "stress": means(now["stresses"])})
        if "equivalent" in now:
            out[-1]["plastic"] = means(now["equivalent"])[:, 0]
    return out


def states(text: str) -> dict[float, dict[str, np.ndarray]]:
    """The tables of a ``.dat`` file by their time: time → title → (rows, columns)."""
    out: dict[float, dict[str, list[list[float]]]] = {}
    rows: list[list[float]] = []
    for line in text.splitlines():
        s = re.sub(r"\s+", " ", line.strip())
        if not s:
            continue
        try:
            rows.append([float(x) for x in s.split()])
        except ValueError:
            m = re.match(r"(.*?)\s*(?:and|for set .* and)?\s*time\s+(\S+)$", s)
            rows = []
            if m:
                out.setdefault(round(float(m.group(2)), 9), {})[m.group(1).strip()] = rows
    return {t: {k: np.array(v) for k, v in q.items()} for t, q in out.items()}


def off(a, b) -> float:
    """The largest difference over the largest value."""
    return float(np.abs(np.asarray(a) - np.asarray(b)).max() / max(np.abs(np.asarray(b)).max(), 1e-300))


def beside(s, case: str, there: dict[str, np.ndarray]) -> dict[str, float]:
    """A state of a :class:`~toporlogy.fem.mesh.part_history.HistorySolution` and one of :func:`run_history`: largest differences
    of displacements, nodal forces, mean stresses and mean plastic strains of the cells."""
    m = s.model
    dim = m.dim
    f = (s.rest[:, s._c(case)][:m.n] + s.F[:m.n, s._c(case)]).reshape(-1, dim)
    pick = [0, 1, 2, 5, 4, 3] if dim == 3 else [0, 1, 2, 3]
    out = {"displacement": off(s.displacement(case), there["displacement"][:, :dim]), "force": off(f, there["force"][:, :dim]),
           "stress": off(s.full_stress(case).mean(axis=1), there["stress"][:, pick])}
    if "plastic" in there:
        out["plastic strain"] = off(s.plastic_strain(case).mean(axis=1), there["plastic"])
    return out


# ------------------------------------------------------------------------------------------------- bricks of 20 nodes
_TWENTY = ((0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2), (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (1, 0, 2),
           (2, 1, 2), (1, 2, 2), (0, 1, 2), (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1))


def bricks20(cells, shape) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """C3D20 cells of the unit cube moved by ``shape(a, b, c)``, an element that this library does not have: nodes (n, 3), elements
    (m, 20) counted from 0, and the places of the nodes in the cube."""
    n = [2 * k + 1 for k in cells]
    grid = np.array([(i, j, k) for k in range(n[2]) for j in range(n[1]) for i in range(n[0]) if i % 2 + j % 2 + k % 2 < 2])
    number = -np.ones(n, int)
    number[tuple(grid.T)] = np.arange(len(grid))
    el = np.array([[number[i + a, j + b, k + c] for a, b, c in _TWENTY] for k in range(0, n[2] - 1, 2) for j in range(0, n[1] - 1, 2)
                   for i in range(0, n[0] - 1, 2)])
    at = grid / (np.array(n) - 1.0)
    return np.column_stack(shape(*at.T)), el, at


def load_of(folder: Path, X, el, sets, material, held, moved, steps: int, before=None) -> np.ndarray:
    """The force of a set of nodes that is moved step by step with large displacements, C3D20R: ``moved`` = (set, direction 1 to 3,
    way), in ``steps`` equal steps; the force of all its nodes in that direction after each. ``before``: stresses along x at the
    points (n, 3) as initial conditions; the first force is then that of a step in which nothing moves."""
    name, comp, way = moved
    out = ["*NODE, NSET=NALL", *(f"{i + 1}, {x:.12e}, {y:.12e}, {z:.12e}" for i, (x, y, z) in enumerate(X)), "*ELEMENT, TYPE=C3D20R, ELSET=EVERY"]
    for i, e in enumerate(el + 1):
        out += [f"{i + 1}, " + ", ".join(map(str, e[:15])) + ",", ", ".join(map(str, e[15:]))]
    for k, on in sets.items():
        out += [f"*NSET, NSET={k}", *(str(i + 1) for i in np.flatnonzero(on))]
    out += ["*MATERIAL, NAME=M", *material, "*SOLID SECTION, ELSET=EVERY, MATERIAL=M"]
    if before is not None:
        g = 1.0 / np.sqrt(3.0)
        out.append("*INITIAL CONDITIONS, TYPE=STRESS")
        for p, (r, s, t) in enumerate((a, b, c) for c in (-g, g) for b in (-g, g) for a in (-g, g)):
            corner = np.array([[a, b, c] for a, b, c in _TWENTY[:8]]) - 1.0
            N = np.prod(1.0 + corner * [r, s, t], axis=1) / 8.0
            v = before(np.einsum("a,eai->ei", N, X[el[:, :8]]))
            out += [f"{i + 1}, {p + 1}, {q:.12e}, 0., 0., 0., 0., 0." for i, q in enumerate(v)]
    out += ["*BOUNDARY", *held]
    ask = [f"*NODE PRINT, NSET={name}, TOTALS=ONLY", "RF", "*END STEP"]
    if before is not None:
        out += ["*STEP, NLGEOM", "*STATIC", "*BOUNDARY", f"{name}, {comp}, {comp}, 0.", *ask]
    out += ["*STEP, NLGEOM, INC=100000", "*STATIC, DIRECT", f"{1.0 / steps:.12e}, 1.", "*BOUNDARY", f"{name}, {comp}, {comp}, {way}", *ask]
    p = folder / "bricks.inp"
    p.write_text("\n".join(out) + "\n")
    run(p)
    return np.array([float(v.split()[comp - 1]) for v in re.findall(r"total force[^\n]*\n\s*\n([^\n]*)\n", p.with_suffix(".dat").read_text())])
