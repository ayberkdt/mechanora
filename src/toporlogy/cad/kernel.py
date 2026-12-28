"""The exact geometry kernel: OpenCASCADE through its Python binding ``cadquery-ocp-novtk`` (extra ``cad``).

It is loaded by the first call that needs it. Everything of the library that does not read or write CAD files works
without it, and a call that needs it raises :class:`NoCadKernel` with the way to get it (ADR-005)."""
from __future__ import annotations

import importlib
from dataclasses import dataclass
from functools import cache
from types import ModuleType
from typing import Any

__all__ = ["LENGTH", "CadKernel", "NoCadKernel", "cad_kernel", "occ"]

LENGTH = "mm"
"""Every length that comes out of a CAD file is in this unit, whatever the unit of the file is."""
_TESTED = "8.0"
_RANGE = ((7, 8), (9, 0))                              # from the first up to, and without, the second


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
    return module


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
