"""FreeCAD documents that others have drawn, looked into without FreeCAD (record GP_G3, FS3).

    python examples/geometry_program/foreign_documents.py LIBRARY OUT.json

LIBRARY: a clone of the FreeCAD library as in ``foreign_parts.py``. 120 documents are drawn by lot (seed 20261230), one from
every category as long as there are enough, and fetched by git. For each: objects, scripted objects, links to other files,
packed files, dimensions with names, and the shapes that are kept in it, read as BREP with their volume. Nothing is run.
Every document is handled in a process of its own with a limit of time and memory."""
from __future__ import annotations

import collections
import json
import os
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

LIMIT, MEMORY = 120.0, 5 * 2 ** 30


def drawn(library: Path, count: int = 120) -> list[str]:
    names = subprocess.run(["git", "ls-tree", "-r", "--name-only", "HEAD"], cwd=library, capture_output=True, text=True, check=True).stdout.splitlines()
    kinds = collections.defaultdict(list)
    for p in sorted(n for n in names if not n.startswith('"') and n.lower().endswith(".fcstd")):
        kinds["/".join(p.split("/")[:2])].append(p)
    rng = random.Random(20261230)
    for v in kinds.values():
        rng.shuffle(v)
    pick: list[str] = []
    turn = 0
    while len(pick) < count:
        more = [v[turn] for _, v in sorted(kinds.items()) if len(v) > turn]
        rng.shuffle(more)
        pick += more[:count - len(pick)]
        turn += 1
    if any(not (library / p).is_file() for p in pick):
        subprocess.run(["git", "-c", "gc.auto=0", "checkout", "-q", "HEAD", "--", *pick], cwd=library, check=True)
    return pick


def one(path: Path) -> None:
    """What one document says; a line is printed after each step."""
    from toporlogy.cad.fcstd import look_into, stored_shapes
    try:
        d = look_into(path)
    except ValueError as e:
        print("@@" + json.dumps({"refused": str(e)[:200]}), flush=True)
        return
    out = {"program": d.program, "objects": len(d.objects), "kinds": dict(collections.Counter(o.kind for o in d.objects).most_common(8)), "scripts": len(d.runs_code),
           "classes": sorted({o.script for o in d.objects if o.script}), "other_files": len(d.other_files), "included": len(d.included), "dimensions": len(d.dimensions),
           "expressions": sum(len(o.expressions) for o in d.objects), "with_shape": sum(o.shape is not None for o in d.objects)}
    print("@@" + json.dumps(out), flush=True)
    shapes, unread, solids, volume = 0, [], 0, 0.0
    for o, p in stored_shapes(path):
        shapes += 1
        if p is None:
            unread.append(o.name)
        elif p.solids:
            solids += len(p.solids)
            volume += p.volume
    print("@@" + json.dumps({"shapes": shapes, "unread": unread, "solids": solids, "volume": volume, "stage": "done"}), flush=True)


def main() -> None:
    if sys.argv[1] == "--one":
        resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
        try:
            one(Path(sys.argv[2]))
        except Exception as e:                                   # noqa: BLE001 - the reason is the result
            print("@@" + json.dumps({"failed": f"{type(e).__name__}: {e}"[:300]}), flush=True)
        return
    library, target = Path(sys.argv[1]), Path(sys.argv[2])
    rows = {}
    for p in drawn(library):
        t, why = time.time(), None
        try:
            r = subprocess.run([sys.executable, __file__, "--one", str(library / p)], capture_output=True, text=True, timeout=LIMIT, env={**os.environ, "OMP_NUM_THREADS": "1"})
            text, why = r.stdout, None if r.returncode == 0 else f"the process ended with {r.returncode}"
        except subprocess.TimeoutExpired as e:
            text, why = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else e.stdout or "", f"limit of {LIMIT:.0f} s"
        out: dict = {}
        for s in (json.loads(x[2:]) for x in text.splitlines() if x.startswith("@@")):
            out |= s
        rows[p] = {**out, **({"stopped": why} if why else {}), "kB": (library / p).stat().st_size // 1024, "seconds": round(time.time() - t, 1)}
        target.write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf-8")
    print(len(rows), "documents")


if __name__ == "__main__":
    main()
