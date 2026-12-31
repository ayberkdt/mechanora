"""A file read for the first time in a process of its own.

The readers of the kernel are not made for damaged files: of 120 files that were damaged on purpose, 4 made the kernel
read for ever and 7 ended the process with a segmentation fault (record GP_G2). Where a file comes from outside and
nobody can wait at the screen, ``limit`` of :func:`toporlogy.cad.files.read_cad` and of
:func:`toporlogy.cad.fcstd.stored_shapes` has it read here first."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

__all__: list[str] = []
_REFUSED = 3


def trouble(path: str | Path, limit: float) -> str | None:
    """Why reading this file does not end well; None when it does."""
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    try:
        r = subprocess.run([sys.executable, __file__, str(path)], capture_output=True, text=True,  # noqa: S603 - ours
                           timeout=limit, env=env)
    except subprocess.TimeoutExpired:
        return f"the kernel did not come to an end with it within {limit:g} s"
    if r.returncode == 0:
        return None
    said = (r.stdout.strip().splitlines() or [""])[-1]
    return said if r.returncode == _REFUSED and said else f"the kernel crashed on it (exit code {r.returncode})"


def _main() -> int:
    path = Path(sys.argv[1])
    try:
        if path.suffix.lower() == ".fcstd":
            from toporlogy.cad.fcstd import stored_shapes
            for _ in stored_shapes(path):
                pass
        else:
            from toporlogy.cad.files import read_cad
            read_cad(path)
    except ValueError as e:
        print(" ".join(str(e).split()))
        return _REFUSED
    return 0


if __name__ == "__main__":
    sys.exit(_main())
