"""One file for all results of a model, however large, that says where every number comes from
(``docs/foundations/prereg/GP_G13a_result_store.md``).

    said = Origin(model=m.fingerprint(), units={"length": "mm", "force": "N", "time": "s"})
    with ResultWriter("bracket.h5", said) as w:
        w.mesh("part", points, {"T10": cells}, geometry=part.fingerprint, faces={"bore": facets})
        w.steps("history", "time", "s")
        u = w.field("displacement", "node", (3,), "mm", mesh="part", steps="history")
        for t, x in run: u.append(t, x)                            # or in pieces: u.append(t, ((slice(0, n), a), …))
    with ResultFile("bracket.h5") as r:
        f = r.field("displacement")
        f.unit, f.mesh, f.origin.model, f.read(-1, slice(0, 100)), f.history([17, 99]), f.extreme()

HDF5 (needs h5py). A field is a table over steps × rows × components that lies on the disk in chunks of about a
megabyte. Writing takes one step, or a part of one, at a time; reading takes what is asked for, and :meth:`extreme` goes
through the file chunk by chunk, so neither needs the whole in memory.

**Rows** are nodes, cells, points of integration (cells × points), faces of the CAD part by their names, whole parts,
or one for the model. **Steps** are times, frequencies, modes with their frequency or factor, load factors, load cases
by their names, or one static state. Values are real or complex (two numbers at the end of a row: every reader of HDF5
understands that); inner variables of a material are fields at points like any other.

**For ParaView** :meth:`ResultFile.index` writes a small ``.xdmf`` whose grids point into the same ``.h5``: nothing is
copied. :meth:`ResultFile.series` makes a :class:`~toporlogy.exchange.fields.FieldSeries` of what is asked for, which
goes into ``.vtu``, ``.pvd`` or an ``.xdmf`` of its own.

**Origin.** Every field names its mesh and its list of steps; the mesh carries its own digest and that of the geometry
that it was made from; the file carries the digests of model and material, the settings of the solver, assumptions,
tolerances, warnings, what was checked, and the versions of the programs. :meth:`ResultFile.expect` refuses a file of
another model, :meth:`ResultFile.check` calculates the digests of the meshes again and finds files whose writing broke
off. Names and texts are data; nothing in a file is executed.
"""
from __future__ import annotations

import json
import math
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from types import TracebackType
from typing import Any

import numpy as np

from toporlogy.core.digest import digest
from toporlogy.exchange.fields import FieldSeries, FieldStep, xdmf_cells

__all__ = ["Origin", "ResultFile", "ResultWriter", "StoredField", "WrongModel"]

FORMAT, VERSION = "toporlogy results", 1
PLACES = ("node", "cell", "point", "face", "part", "model")
STEPS = ("static", "time", "frequency", "mode", "load factor", "case")
CHUNK = 1 << 20                                                                                 # bytes


class WrongModel(ValueError):
    """The results belong to another model, mesh or geometry."""


def _h5() -> Any:
    try:
        import h5py
    except ImportError as e:
        raise ImportError("result files need h5py: pip install 'toporlogy[exchange]'") from e
    return h5py


@dataclass(frozen=True)
class Origin:
    """Where results come from. ``model``: digest of the calculated model; ``units``: of length, force, time, and more;
    ``material``: digest or source; ``solver``: its settings; ``status``: what was checked, in words."""

    model: str
    units: Mapping[str, str]
    material: str = ""
    solver: Mapping[str, Any] = field(default_factory=dict)
    assumptions: tuple[str, ...] = ()
    tolerances: Mapping[str, float] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()
    status: str = "not verified"
    programs: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.model or not {"length", "force"} <= set(self.units):
            raise ValueError("a digest of the model and the units of length and force are needed")


def _versions() -> dict[str, str]:
    from importlib.metadata import PackageNotFoundError, version
    out = {}
    for name in ("toporlogy", "numpy", "h5py"):
        try:
            out[name] = version(name)
        except PackageNotFoundError:
            out[name] = "not installed as a package"
    return out


class ResultWriter:
    """A new file; an existing one is only replaced with ``replace=True``. Use it in a ``with`` block: a file that was
    not finished says so."""

    def __init__(self, path: str | Path, origin: Origin, replace: bool = False, compress: bool = True) -> None:
        self.path = Path(path)
        if self.path.exists() and not replace:
            raise FileExistsError(f"{self.path} is there already; replace=True writes over it")
        self.file = _h5().File(self.path, "w")
        self.compress = compress
        self.file.attrs.update({"format": FORMAT, "version": VERSION, "complete": False,
                                "origin": json.dumps(asdict(origin) | {"programs": {**_versions(), **origin.programs}}),
                                "written": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
        for g in ("meshes", "steps", "fields"):
            self.file.create_group(g)

    def __enter__(self) -> ResultWriter:
        return self

    def __exit__(self, kind: type[BaseException] | None, e: BaseException | None, tb: TracebackType | None) -> None:
        self.close(kind is None)

    def close(self, complete: bool = True) -> None:
        if self.file:
            self.file.attrs["complete"] = bool(complete)
            self.file.close()

    def mesh(self, name: str, points: np.ndarray, cells: Mapping[str, np.ndarray], geometry: str = "",
             faces: Mapping[str, np.ndarray] | None = None, places: Mapping[str, np.ndarray] | None = None,
             solver_mesh: str = "") -> str:
        """Points, cells of any kinds, and for the faces of the CAD part their (cell, facet) pairs. ``places``: name →
        4 × 4 matrix, where instances of this part stand in an assembly. Returns the digest of the mesh."""
        g = self._new("meshes", name)
        X = np.asarray(points, float)
        own = {k: np.asarray(c, np.int64) for k, c in cells.items()}
        g.create_dataset("points", data=X, **self._how(X.shape[1:], 8, len(X)))
        for k, c in own.items():
            g.create_dataset(f"cells/{k}", data=c)
        try:
            head, top = xdmf_cells(own)
            g.create_dataset("cells for xdmf", data=top).attrs["topology"] = json.dumps(head)
        except ValueError:
            pass                                                             # cells that XDMF does not know: no index()
        g.attrs["order of the kinds"] = json.dumps(list(own))
        for k, f in (faces or {}).items():
            g.create_dataset(f"faces/{_key(k)}", data=np.asarray(f, np.int64)).attrs["name"] = k
        for k, T in (places or {}).items():
            g.create_dataset(f"places/{_key(k)}", data=np.asarray(T, float).reshape(4, 4)).attrs["name"] = k
        d = _mesh_digest(X, own)
        g.attrs.update({"digest": d, "geometry": geometry, "model mesh": solver_mesh})
        return d

    def steps(self, name: str, kind: str, unit: str = "") -> None:
        """A list of steps that fields share. The value of a step is given with the first field that reaches it."""
        if kind not in STEPS:
            raise ValueError(f"steps: {', '.join(STEPS)}, got {kind!r}")
        g = self._new("steps", name)
        g.create_dataset("values", (0,), maxshape=(None,), dtype="f8", chunks=(1024,))
        g.create_dataset("names", (0,), maxshape=(None,), dtype=_h5().string_dtype(), chunks=(256,))
        g.attrs.update({"kind": kind, "unit": unit})

    def field(self, name: str, place: str, components: Sequence[int] = (), unit: str = "", *, mesh: str = "",
              steps: str = "", rows: int | None = None, points: int | None = None, dtype: Any = float,
              labels: Sequence[str] = (), about: str = "") -> _FieldWriter:
        """A field to be written step by step. ``rows``: how many there are; nodes of the mesh for ``node``, its cells
        (kinds in the order in which they were given) for ``cell`` and ``point``, the named faces for ``face``, if
        nothing is given. ``points`` of integration per cell. ``labels`` of the components; ``about``: anything else."""
        if place not in PLACES:
            raise ValueError(f"place: {', '.join(PLACES)}, got {place!r}")
        if place in ("node", "cell", "point", "face") and mesh not in self.file["meshes"]:
            raise ValueError(f"{name}: no mesh {mesh!r} in the file")
        if steps and steps not in self.file["steps"]:
            raise ValueError(f"{name}: no list of steps {steps!r} in the file")
        if (place == "point") != (points is not None):
            raise ValueError(f"{name}: points of integration are given for the place 'point' and only there")
        m = self.file["meshes"][mesh] if mesh else None
        if rows is None:
            rows = 1 if m is None else {"node": len(m["points"]), "face": len(m.get("faces", ())),
                                        "part": 1, "model": 1}.get(place, sum(len(c) for c in m["cells"].values()))
        shape = (int(rows), *([int(points)] if points is not None else []), *map(int, components))
        t = np.dtype(dtype)
        if t.kind not in "fc":
            raise ValueError(f"{name}: real or complex numbers, got {t}")
        two = t.kind == "c"
        if two:
            shape, t = (*shape, 2), np.dtype(f"f{t.itemsize // 2}")
        parent = self.file["fields"]
        if not name or "/" in name or name in parent:
            raise ValueError(f"fields: a new name without a slash is needed, got {name!r}")
        d = parent.create_dataset(name, (0, *shape), maxshape=(None, *shape), dtype=t,
                                  chunks=(1, _rows_of_a_chunk(shape[1:], t.itemsize, shape[0]), *shape[1:]),
                                  **({"compression": "gzip", "compression_opts": 1, "shuffle": True}
                                     if self.compress else {}))
        d.attrs.update({"place": place, "unit": unit, "mesh": mesh, "steps": steps, "labels": json.dumps(list(labels)),
                        "complex": two, "about": about, "mesh digest": "" if m is None else m.attrs["digest"]})
        return _FieldWriter(self, d, steps)

    def _new(self, where: str, name: str) -> Any:
        if not name or "/" in name or name in self.file[where]:
            raise ValueError(f"{where}: a new name without a slash is needed, got {name!r}")
        return self.file[where].create_group(name)

    def _how(self, rest: tuple[int, ...], size: int, rows: int) -> dict[str, Any]:
        if not self.compress or not rows:
            return {}
        return {"chunks": (_rows_of_a_chunk(rest, size, rows), *rest), "compression": "gzip", "compression_opts": 1,
                "shuffle": True}


def _rows_of_a_chunk(rest: Sequence[int], size: int, rows: int) -> int:
    return int(min(max(1, CHUNK // max(size * math.prod(rest), 1)), max(rows, 1)))


def _key(name: str) -> str:
    return name.replace("/", "|")


def _mesh_digest(X: np.ndarray, cells: Mapping[str, np.ndarray]) -> str:
    return digest("mesh", X, sorted(cells), [cells[k] for k in sorted(cells)])


class _FieldWriter:
    def __init__(self, w: ResultWriter, d: Any, steps: str) -> None:
        self.w, self.d, self.steps = w, d, steps

    def append(self, value: float, data: np.ndarray | Iterable[tuple[slice, np.ndarray]], name: str = "") -> int:
        """The next step. ``value``: its time, frequency or factor; it must be the one that other fields gave for this
        step. ``data``: all rows, or pairs of rows and their values that cover all of them once. ``name`` of the step,
        as of a load case. Returns its number. If something is wrong with a step, none of it is kept."""
        k = self.d.shape[0]
        old = -1
        if self.steps:
            v, names = (self.w.file["steps"][self.steps][q] for q in ("values", "names"))
            old = len(v)
            if k < old and (v[k] != value or (name and names.asstr()[k] != name)):
                raise ValueError(f"step {k} of {self.steps!r} is {float(v[k])!r} {names.asstr()[k]!r}, not {value!r} "
                                 f"{name!r}")
            if k > old:
                raise ValueError(f"step {k} comes before step {old}")
            if not math.isfinite(value):
                raise ValueError(f"step {k} of {self.steps!r}: a finite number is needed, got {value!r}")
        elif k:
            raise ValueError("a field without a list of steps has one step")
        try:
            self._write(k, ((slice(0, len(data)), data),) if isinstance(data, np.ndarray) else data)
        except BaseException:
            self.d.resize(k, axis=0)
            raise
        if k == old:
            v.resize((k + 1,))
            names.resize((k + 1,))
            v[k], names[k] = value, name
        return int(k)

    def _write(self, k: int, data: Iterable[tuple[slice, np.ndarray]]) -> None:
        two = bool(self.d.attrs["complex"])
        rest = self.d.shape[2:]
        self.d.resize(k + 1, axis=0)
        done = 0
        for rows, a in data:
            a = np.asarray(a)
            if two:
                a = np.stack([a.real, a.imag], axis=-1)
            elif a.dtype.kind == "c":
                raise ValueError(f"{self.d.name}: complex values for a field of real ones")
            if rows.start != done or a.shape != (rows.stop - rows.start, *rest):
                raise ValueError(f"{self.d.name}: rows {rows} with values {a.shape}; the next row is {done} and a row "
                                 f"has {rest}")
            self.d[k, rows] = a
            done = rows.stop
        if done != self.d.shape[1]:
            raise ValueError(f"{self.d.name}: {done} of {self.d.shape[1]} rows were given")


class StoredField:
    """A field in a file. Nothing is read before it is asked for."""

    def __init__(self, r: ResultFile, d: Any) -> None:
        self._r, self._d = r, d
        a = d.attrs
        self.name = str(d.name).split("/", 2)[2]
        self.place, self.unit, self.mesh, self.about = (str(a[k]) for k in ("place", "unit", "mesh", "about"))
        self.labels = tuple(json.loads(a["labels"]))
        self.complex = bool(a["complex"])
        self.shape = tuple(int(v) for v in d.shape)[:-1 if self.complex else None]
        self.origin = r.origin
        self._steps = str(a["steps"])

    @property
    def steps(self) -> np.ndarray:
        """Times, frequencies or factors of the steps, NaN for a field without a list."""
        return np.array(self._r.file["steps"][self._steps]["values"][:self.shape[0]]) if self._steps else \
            np.full(self.shape[0], np.nan)

    @property
    def names(self) -> tuple[str, ...]:
        """The names of the steps, as of load cases."""
        return tuple(self._r.file["steps"][self._steps]["names"].asstr()[:self.shape[0]]) if self._steps else \
            ("",) * self.shape[0]

    def _of(self, a: Any) -> np.ndarray:
        a = np.asarray(a)
        return a[..., 0] + 1j * a[..., 1] if self.complex else a

    @property
    def kind(self) -> str:
        """What the steps are, and in which unit."""
        g = self._r.file["steps"][self._steps] if self._steps else None
        return "static" if g is None else f"{g.attrs['kind']} {g.attrs['unit']}".strip()

    def read(self, step: int = 0, rows: Any = slice(None)) -> np.ndarray:
        """Some rows of one step (rows ascending)."""
        return self._of(self._d[range(self.shape[0])[step], rows])

    def history(self, rows: Any) -> np.ndarray:
        """(steps, …) of a row or of some."""
        return self._of(self._d[:, rows])

    def pieces(self) -> Iterable[tuple[int, slice, np.ndarray]]:
        """Step, rows and values, chunk by chunk."""
        n = self._d.chunks[1]
        for k in range(self.shape[0]):
            for s in range(0, self.shape[1], n):
                rows = slice(s, min(s + n, self.shape[1]))
                yield k, rows, self._of(self._d[k, rows])

    def extreme(self, of: Callable[[np.ndarray], np.ndarray] | None = None) -> tuple[float, int, int]:
        """The largest value, its step and its row, over the whole file. ``of``: from the values (n, …) of some rows to
        one number for each row, the largest absolute component if nothing is given. NaN is passed over."""
        f = of or (lambda a: np.abs(a.reshape(len(a), -1)).max(axis=1))
        best = (-math.inf, -1, -1)
        for k, rows, a in self.pieces():
            v = np.asarray(f(a), float)
            if np.isfinite(v).any():
                i = int(np.nanargmax(np.where(np.isfinite(v), v, np.nan)))
                if v[i] > best[0]:
                    best = float(v[i]), k, rows.start + i
        return best


class ResultFile:
    """An existing file, read only."""

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.file = _h5().File(self.path, "r")
        a = self.file.attrs
        if a.get("format") != FORMAT:
            self.file.close()
            raise ValueError(f"{self.path.name} is no file of results of this library")
        if int(a["version"]) > VERSION:
            self.file.close()
            raise ValueError(f"{self.path.name} was written in version {a['version']}; this library reads {VERSION}")
        said: dict[str, Any] = {k: tuple(v) if isinstance(v, list) else v for k, v in json.loads(a["origin"]).items()}
        self.origin = Origin(**said)
        self.complete = bool(a["complete"])

    def __enter__(self) -> ResultFile:
        return self

    def __exit__(self, *_: object) -> None:
        self.file.close()

    @property
    def fields(self) -> tuple[str, ...]:
        return tuple(self.file["fields"])

    @property
    def meshes(self) -> tuple[str, ...]:
        return tuple(self.file["meshes"])

    def field(self, name: str) -> StoredField:
        if name not in self.file["fields"]:
            raise KeyError(f"no field {name!r}; there are {', '.join(self.fields)}")
        return StoredField(self, self.file["fields"][name])

    def mesh(self, name: str) -> tuple[np.ndarray, dict[str, np.ndarray]]:
        g = self.file["meshes"][name]
        return np.array(g["points"]), {k: np.array(g["cells"][k]) for k in json.loads(g.attrs["order of the kinds"])}

    def named(self, mesh: str, what: str = "faces") -> dict[str, np.ndarray]:
        """The (cell, facet) pairs of the faces of the CAD part, or the ``places`` of a part in an assembly."""
        g = self.file["meshes"][mesh].get(what, {})
        return {str(d.attrs["name"]): np.array(d) for d in g.values()}

    def expect(self, model: str | None = None, geometry: str | None = None, mesh: str | None = None) -> ResultFile:
        """The file if it belongs to these digests; :class:`WrongModel` if not."""
        if model is not None and model != self.origin.model:
            raise WrongModel(f"{self.path.name} has results of the model {self.origin.model}, not of {model}")
        own = {k: (str(g.attrs["geometry"]), str(g.attrs["digest"])) for k, g in self.file["meshes"].items()}
        if geometry is not None and geometry not in {a for a, _ in own.values()}:
            raise WrongModel(f"{self.path.name} has no mesh of the geometry {geometry}")
        if mesh is not None and mesh not in {b for _, b in own.values()}:
            raise WrongModel(f"{self.path.name} has no mesh {mesh}")
        return self

    def check(self) -> list[str]:
        """What is wrong with the file: writing that broke off, meshes that are not those of their digest, fields of
        another mesh or with fewer steps than their list."""
        out = [] if self.complete else ["the writing was not finished"]
        for k, g in self.file["meshes"].items():
            X, cells = self.mesh(k)
            if _mesh_digest(X, cells) != g.attrs["digest"] or (
                    "cells for xdmf" in g and not np.array_equal(xdmf_cells(cells)[1], g["cells for xdmf"])):
                out.append(f"the mesh {k!r} was changed after its digest was made")
        for name in self.fields:
            d = self.file["fields"][name]
            m, s = str(d.attrs["mesh"]), str(d.attrs["steps"])
            if m and self.file["meshes"][m].attrs["digest"] != d.attrs["mesh digest"]:
                out.append(f"the field {name!r} belongs to another mesh than {m!r}")
            n = len(self.file["steps"][s]["values"]) if s else 1
            if d.shape[0] != n:
                out.append(f"the field {name!r} has {d.shape[0]} of {n} steps")
        return out

    # ---------------------------------------------------------------------------------- for other programs
    def _shown(self, mesh: str, fields: Sequence[str] | None) -> tuple[list[StoredField], str]:
        """Fields at nodes and cells of a mesh that share their steps."""
        every = [self.field(n) for n in (fields if fields is not None else self.fields)]
        own = [f for f in every if f.mesh == mesh and f.place in ("node", "cell")]
        if fields is not None and len(own) < len(every):
            raise ValueError(f"only fields at the nodes or cells of the mesh {mesh!r}: "
                             f"{', '.join(f.name for f in every if f not in own)} is none")
        of = {f._steps for f in own}
        if len(of) > 1:
            raise ValueError("fields with different steps: " + "; ".join(
                f"{k or 'static'}: {', '.join(f.name for f in own if f._steps == k)}" for k in sorted(of)))
        return own, next(iter(of), "")

    def series(self, mesh: str, fields: Sequence[str] | None = None, steps: Sequence[int] | None = None) -> FieldSeries:
        """Fields of some steps in memory, for :func:`~toporlogy.exchange.fields.write_fields`. Complex values become
        two fields, "name (real)" and "name (imaginary)"."""
        own, _ = self._shown(mesh, fields)
        X, cells = self.mesh(mesh)
        ends = np.cumsum([0, *(len(c) for c in cells.values())])
        out = []
        n = max((f.shape[0] for f in own), default=1)
        for k in range(n) if steps is None else steps:
            v = own[0].steps[k] if own else 0.0
            q = FieldStep(float(k if np.isnan(v) else v), own[0].names[k] if own else "")
            for f in own:
                a = f.read(k)
                a = a.reshape(len(a), -1) if a.ndim > 2 else a
                for name, b in ((f"{f.name} (real)", a.real), (f"{f.name} (imaginary)", a.imag)) if f.complex else (
                        (f.name, a),):
                    q.units[name] = f.unit
                    if f.place == "node":
                        q.point[name] = b
                    else:
                        q.cell[name] = {c: b[i:j] for c, i, j in zip(cells, ends[:-1], ends[1:], strict=True)}
            out.append(q)
        return FieldSeries(X, cells, out, meta={"units": dict(self.origin.units), "fingerprint": self.origin.model,
                                                "status": self.origin.status})

    def index(self, path: str | Path, mesh: str, fields: Sequence[str] | None = None) -> Path:
        """An ``.xdmf`` for ParaView that points into this file, which must stay beside it."""
        p = Path(path)
        if p.suffix != ".xdmf" or p.resolve().parent != self.path.resolve().parent:
            raise ValueError("an .xdmf in the folder of the .h5 is needed")
        own, _ = self._shown(mesh, fields)
        g = self.file["meshes"][mesh]
        root = ET.Element("Xdmf", {"Version": "3.0"})
        home = ET.SubElement(root, "Domain")
        n = max((f.shape[0] for f in own), default=1)
        if n > 1:
            home = ET.SubElement(home, "Grid", {"Name": "steps", "GridType": "Collection",
                                                "CollectionType": "Temporal"})

        def item(parent: ET.Element, d: Any) -> None:
            whole = d.dtype.kind in "iu"
            ET.SubElement(parent, "DataItem", {
                "NumberType": "Int" if whole else "Float", "Precision": str(d.dtype.itemsize), "Format": "HDF",
                "Dimensions": " ".join(map(str, d.shape))}).text = f"{self.path.name}:{d.name}"
        if "cells for xdmf" not in g:
            raise ValueError(f"the mesh {mesh!r} has cells that XDMF does not know: {', '.join(g['cells'])}")
        head = json.loads(g["cells for xdmf"].attrs["topology"])
        cells = sum(len(c) for c in g["cells"].values())
        for k in range(n):
            grid = ET.SubElement(home, "Grid", {"Name": (own[0].names[k] if own else "") or f"step {k}",
                                                "GridType": "Uniform"})
            if n > 1:
                v = own[0].steps[k]
                ET.SubElement(grid, "Time", {"Value": repr(float(k if np.isnan(v) else v))})
            item(ET.SubElement(grid, "Topology", {**head, "NumberOfElements": str(cells)}), g["cells for xdmf"])
            item(ET.SubElement(grid, "Geometry", {"GeometryType": "XYZ"}), g["points"])
            for f in own:
                d, m = f._d, math.prod(f.shape[2:])
                kind = {1: "Scalar", 3: "Vector", 9: "Tensor"}.get(m, "Matrix")
                for j, name in enumerate((f"{f.name} (real)", f"{f.name} (imaginary)") if f.complex else (f.name,)):
                    a = ET.SubElement(grid, "Attribute", {"Name": name, "AttributeType": kind,
                                                          "Center": "Node" if f.place == "node" else "Cell"})
                    count = [1, *d.shape[1:]]
                    start = [k] + [0] * (d.ndim - 1)
                    if f.complex:
                        start[-1], count[-1] = j, 1
                    size = f"{f.shape[1]} {m}" if len(f.shape) > 2 else str(f.shape[1])
                    slab = ET.SubElement(a, "DataItem", {"ItemType": "HyperSlab", "Type": "HyperSlab",
                                                         "Dimensions": size})
                    ET.SubElement(slab, "DataItem", {"Dimensions": f"3 {d.ndim}", "Format": "XML"}).text = " ".join(
                        map(str, [*start, *([1] * d.ndim), *count]))
                    item(slab, d)
        ET.indent(root)
        ET.ElementTree(root).write(p, encoding="utf-8", xml_declaration=True)
        return p
