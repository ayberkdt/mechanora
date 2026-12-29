"""The exact geometry kernel: OpenCASCADE through its Python binding ``cadquery-ocp-novtk`` (extra ``cad``).

It is loaded by the first call that needs it. Everything of the library that does not read or write CAD files works
without it, and a call that needs it raises :class:`NoCadKernel` with the way to get it (ADR-005)."""
from __future__ import annotations

import importlib
import re
import tempfile
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from types import ModuleType
from typing import Any

__all__ = ["LENGTH", "CadKernel", "NoCadKernel", "brep_shape", "cad_kernel", "occ"]

LENGTH = "mm"
"""Every length that comes out of a CAD file is in this unit, whatever the unit of the file is."""
_TESTED = "8.0"
_RANGE = ((7, 8), (9, 0))                              # from the first up to, and without, the second
_LONG = re.compile(rb"[-+]?(?=[0-9.]{25})[0-9]+(?:\.[0-9]*)?(?:[eE][-+]?[0-9]+)?")


class NoCadKernel(ImportError):
    """The kernel is not installed, or it is of a version that this library does not know."""


@dataclass(frozen=True)
class CadKernel:
    """What is installed. ``tested``: the tests of this library ran with this version."""

    name: str
    version: str
    binding: str
    tested: bool


def _numbers(version: str) -> tuple[int, int]:
    a, _, rest = version.partition(".")
    b = rest.partition(".")[0]
    return int(a), int(b or 0)


@cache
def occ() -> Any:
    """The names of OpenCASCADE (:mod:`toporlogy.cad._occ`)."""
    try:
        module: ModuleType = importlib.import_module("toporlogy.cad._occ")
    except ModuleNotFoundError as e:
        raise NoCadKernel("CAD files need the package cadquery-ocp-novtk: pip install 'toporlogy[cad]'") from e
    except ImportError as e:
        raise NoCadKernel(f"the installed cadquery-ocp does not have what this library uses ({e}); "
                          f"tested with {_TESTED}: pip install 'toporlogy[cad]'") from e
    version = str(importlib.import_module("OCP").__version__)
    if not _RANGE[0] <= _numbers(version) < _RANGE[1]:
        raise NoCadKernel(f"OpenCASCADE {version} is outside the range that this library knows (7.8 up to 8.x)")
    _quiet(module)
    _alone(module)
    return module


def _alone(K: Any) -> None:
    """Netgen brings an OpenCASCADE of its own and opens it to every library that is loaded later. Loaded before this
    binding, its functions stand in for those of the binding, and a box has a volume but no faces. The other order
    works."""
    box = K.BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Shape()
    e, faces = K.TopExp_Explorer(box, K.TopAbs_ShapeEnum.TopAbs_FACE), 0
    while e.More():
        faces += 1
        e.Next()
    if faces != 6 or box.ShapeType() != K.TopAbs_ShapeEnum.TopAbs_SOLID:
        raise NoCadKernel("another OpenCASCADE was loaded first (netgen and ngsolve bring one), and the two do not "
                          "work in one program in this order: call toporlogy.cad.kernel.occ() before importing them")


def _quiet(K: Any) -> None:
    """The kernel reports every file that it writes on the standard output; only failures are left."""
    messenger = K.Message.DefaultMessenger_s()
    try:
        for p in messenger.Printers():
            p.SetTraceLevel(K.Message_Gravity.Message_Fail)
    except (AttributeError, TypeError):                                    # bindings that do not hand out the list
        messenger.RemovePrinters(importlib.import_module("OCP.Message").Message_PrinterOStream.get_type_descriptor_s())


def cad_kernel() -> CadKernel:
    """Name and version; raises :class:`NoCadKernel` when there is none."""
    occ()
    ocp = importlib.import_module("OCP")
    version = str(ocp.__version__)
    return CadKernel("OpenCASCADE", version, "cadquery-ocp", version.startswith(_TESTED + "."))


def brep_shape(data: bytes, binary: bool = False) -> Any | None:
    """The shape of a BREP file from its content; None where the kernel does not find one in it.

    The reader of the kernel (8.0.1) does not come to an end, or loses its place, at a number of thirty or more
    characters, and FreeCAD writes the ends of a line without end with a hundred digits. Such numbers are handed on in
    their short form, which is the same double. It also reads for ever in some files that were cut off: a text that
    holds fewer shapes than it announces is not handed on."""
    K = occ()
    shape = K.TopoDS_Shape()
    if not binary:
        said = re.search(rb"^TShapes (\d+)", data, re.M)
        if said is None or len(re.findall(rb"\*[ \t\r]*$", data[said.end():], re.M)) < int(said.group(1)):
            return None
        data = _LONG.sub(lambda m: repr(float(m.group())).encode(), data)
    with tempfile.TemporaryDirectory() as folder:
        f = Path(folder) / "shape"
        f.write_bytes(data)
        try:
            ok = K.BinTools.Read_s(shape, str(f)) if binary else K.BRepTools.Read_s(shape, str(f), K.BRep_Builder())
        except Exception as e:
            if type(e).__module__.startswith("OCP"):                                  # a number that points nowhere
                return None
            raise
    return None if not ok or shape.IsNull() else shape
