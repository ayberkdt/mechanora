"""GP_G14a: what depends on what (docs/foundations/prereg/GP_G14a_thread.md)."""
from __future__ import annotations

import functools
import hashlib
import json
import os
import shutil
import subprocess
import sys
import textwrap
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import scipy.sparse as sp

from _cad_samples import cad_test
from toporlogy.core.code_digest import HiddenInput, code_of
from toporlogy.workflow.thread import CannotKeep, ResultStore, DigitalThread, value_digest

SRC = str(Path(__file__).resolve().parents[2] / "src")


def mixed(*parts: Any) -> int:
    """A number that changes with any of its arguments."""
    return int.from_bytes(hashlib.sha256(json.dumps(parts).encode()).digest()[:6], "big")


def helper_of(k: int) -> Callable[[int], int]:
    def more(x: int) -> int:
        return mixed("more", k, x)
    return more


def _maker(i: int, names: list[str], constant: Any, helper: Callable[[int], int]) -> Callable[..., int]:
    """A step with a value and a function around it, whose arguments have the given names."""
    body = f"def f({', '.join(names)}):\n    return helper(mixed({i}, constant, {', '.join(names)}))\n"
    space: dict[str, Any] = {"mixed": mixed, "constant": constant, "helper": helper, "__name__": "a_script"}
    exec(body, space)                                                                       # noqa: S102 - the text is made here
    return space["f"]                                                                                    # type: ignore[no-any-return]


@pytest.mark.parametrize("block", range(4))
def test_dt1_random_graphs(block: int, tmp_path: Path) -> None:
    rng = np.random.default_rng(140 + block)
    changes = 0
    for g in range(10):
        n_sources, n = int(rng.integers(2, 6)), int(rng.integers(6, 25))
        sources: dict[str, Any] = {f"s{i}": int(rng.integers(0, 1000)) for i in range(n_sources)}
        steps: dict[str, dict[str, Any]] = {}
        for i in range(n):
            there = [*sources, *steps]
            takes = sorted(rng.choice(there, size=min(len(there), int(rng.integers(1, 4))), replace=False).tolist())
            steps[f"t{i}"] = {"i": i, "takes": takes, "constant": [int(rng.integers(0, 99)), {"a": 1.5}], "helper": helper_of(0)}
        order = rng.permutation(n)                                                     # the steps are given in any order

        def built(folder: Path, sources: dict[str, Any] = sources, steps: dict[str, dict[str, Any]] = steps, order: np.ndarray = order) -> DigitalThread:
            t = DigitalThread(folder)
            for k, v in sources.items():
                t.given(k, v)
            for i in order:
                s = steps[f"t{i}"]
                t.step(f"t{i}", _maker(s["i"], s["takes"], s["constant"], s["helper"]))
            return t
        folder = tmp_path / f"{g}"
        t = built(folder)
        t.run(*steps)
        assert all(q.true for q in t.state().values()) and t.counted == dict.fromkeys(steps, 1)
        for k in range(10):
            what = int(rng.integers(0, 5))
            who = str(rng.choice([*sources])) if what == 0 else str(rng.choice([*steps]))
            if what == 0:
                sources[who] += 1000 + k                                                          # never a value that was there
            elif what == 1:
                steps[who]["constant"] = [steps[who]["constant"][0] + 100 + k, {"a": 1.5}]
            elif what == 2:
                steps[who]["constant"] = [steps[who]["constant"][0], {"a": np.nextafter(steps[who]["constant"][1]["a"], 9.0)}]
            elif what == 3:
                steps[who]["i"] += 1000 + k
            else:
                steps[who]["helper"] = helper_of(k + 1)
            t = built(folder)
            follow = set() if who in sources else {who}                                                   # the oracle: by hand
            grown = True
            while grown:
                new = {q for q, s in steps.items() if (follow | {who}) & set(s["takes"])} - follow
                follow |= new
                grown = bool(new)
            wrong = {q for q, s in t.state().items() if not s.true}
            assert wrong == follow and t.after(who) == follow - {who}, (g, k, what, who)
            got = t.run(*steps)
            assert t.counted == dict.fromkeys(follow, 1)
            fresh = built(tmp_path / "fresh")
            assert got == fresh.run(*steps)
            shutil.rmtree(tmp_path / "fresh")
            changes += 1
    print("DT1", changes, "changes")


def test_dt2_the_same_result_again(tmp_path: Path) -> None:
    t = DigitalThread(tmp_path)
    t.given("x", 3.4)
    t.step("whole", lambda x: round(x))
    t.step("next", lambda whole: whole * 2)
    t.step("last", lambda next, x: next + round(x, 0))
    assert t.run("last") == 9.0
    t.given("x", 3.3)
    s = t.state()
    assert not s["whole"].true and s["whole"].why == ("x: 3.4 -> 3.3",) and s["whole"].sure
    assert not s["next"].true and not s["next"].sure and s["next"].why == ("follows 'whole'",)
    assert t.run("next") == 6 and t.counted == {"whole": 2, "next": 1, "last": 1}
    assert t.state()["next"].true and not t.state()["last"].true                                 # takes x itself
    with pytest.raises(ValueError, match="circle"):
        t.step("whole", lambda last: last)


def test_dt3_nearly_the_same() -> None:
    v = [3, 3.0, True, "3", None, [3], (3,), [3.0], {"a": 3}, {"a": 3.0}, {3: "a"}, {3.0: "a"}, 0.0, -0.0, np.nextafter(3.0, 4.0), float("nan"), float("inf"),
         np.float32(3), np.float64(3), np.array(3), np.array([3]), np.array([3.0]), np.array([3.0], np.float32), np.array([[3.0]]), b"3", {3}, frozenset({3}), 3j,
         np.array([0.0]), np.array([-0.0]), np.array([np.nan]), "", [], (), {}, sp.csr_matrix([[3.0]])]
    d = [value_digest(x) for x in v]
    assert len(set(d)) == len(v), [(v[i], v[j]) for i in range(len(v)) for j in range(i) if d[i] == d[j]]
    assert value_digest({"a": [1, (2.5, "x")], "b": np.arange(4)}) == value_digest({"a": [1, (2.5, "x")], "b": np.arange(4)})
    assert value_digest(np.arange(6).reshape(2, 3)) == value_digest(np.asfortranarray(np.arange(6).reshape(2, 3)))
    assert value_digest({5, 1, 3}) == value_digest({3, 5, 1})
    for bad in (object(), np.array([object()]), lambda: 1, {"a": [print]}):
        with pytest.raises(CannotKeep):
            value_digest(bad)
    print("DT3", len(v), "values apart")


def _same(a: Any, b: Any) -> bool:
    if isinstance(a, np.ndarray):
        return isinstance(b, np.ndarray) and a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()
    if isinstance(a, dict):
        return type(b) is dict and list(a) == list(b) and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, list | tuple):
        return type(a) is type(b) and len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b, strict=True))
    if sp.issparse(a):
        return bool((a != b).nnz == 0) and a.shape == b.shape
    if hasattr(a, "__dataclass_fields__"):
        return type(a) is type(b) and all(_same(getattr(a, k), getattr(b, k)) for k in a.__dataclass_fields__)
    return bool(type(a) is type(b) and (a == b or (a != a and b != b)))


def test_dt4_values_come_back(tmp_path: Path) -> None:
    from toporlogy.fem.mesh.mesh import box
    from toporlogy.fem.mesh.model import Elastic
    from toporlogy.workflow.reshape import Duty
    rng = np.random.default_rng(4)
    values = {"table": {"a": [1, 2.5, None, True, "ü"], "b": (1, [2, (3,)]), "c": {4: "x", (1, 2): 5.0}, "~": 1, "n": float("nan"), "i": -float("inf")},
              "arrays": [rng.normal(size=(3, 0, 2)), rng.normal(size=5) + 1j, np.arange(7, dtype=np.int8), np.array([True, False]), np.array(["a", "bcd"]), np.float32(1 / 3)],
              "sparse": sp.random(30, 20, 0.2, "csr", rng=1) if "rng" in sp.random.__code__.co_varnames else sp.random(30, 20, 0.2, "csr", random_state=1),
              "mesh": box(3, 2, 2, 3.0, 2.0, 1.0, element="T10"), "duty": Duty(("a",), {"c": (("b", (1.0, 0.0, 2.0)),)}, Elastic(E=1.0, nu=0.3, rho=2.0)),
              "bytes": b"\x00\xff", "sets": [{1, 2}, frozenset({"a"})]}
    t = DigitalThread(tmp_path)
    for k, v in values.items():
        t.given(k, v)
        t.step(f"copy of {k}", lambda v: v, v=k)
        assert _same(t.run(f"copy of {k}"), v), k
        x = t.run(k)
        assert _same(x, v) and (x is not v or isinstance(v, bytes))
    a = np.arange(3.0)                                                              # changed from outside after it was given
    t.given("a", a)
    t.step("sum", lambda a: float(a.sum()))
    a[0] = 100.0
    assert t.run("sum") == 3.0

    def writes(folder: str) -> Path:
        p = Path(folder) / "out.txt"
        p.write_text("content")
        return p
    t.given("folder", str(tmp_path))
    t.step("written", writes)
    p = t.run("written")
    (tmp_path / "out.txt").write_text("other")
    assert p.read_text() == "content" and t.run("written").read_bytes() == b"content"


@cad_test
def test_dt4_cad_parts_come_back(tmp_path: Path) -> None:
    from _cad_templates import DESIGNS
    t = DigitalThread(tmp_path)
    for name, d in DESIGNS.items():
        p = d.make().part()
        t.given(name, p)
        t.step(f"copy of {name}", lambda v: v, v=name)
        q = t.run(f"copy of {name}")
        assert q.counts == p.counts and q.name == p.name and q.fingerprint == p.fingerprint
        for f, g in zip(p.faces, q.faces, strict=True):
            assert (f.name, f.kind, f.area, f.centre, f.uv, f.sense, f.inside, f.wires) == (g.name, g.kind, g.area, g.centre, g.uv, g.sense, g.inside, g.wires)
        assert value_digest(q) == value_digest(p) == value_digest(d.make().part())
    print("DT4", list(DESIGNS), "bit by bit")


def test_dt5_code(tmp_path: Path) -> None:
    pkg = tmp_path / "pkg_dt5"
    pkg.mkdir()
    texts = {"__init__.py": "", "a.py": "from pkg_dt5 import b\nimport numpy as np\n\ndef f(x):\n    from pkg_dt5.late import g\n    return b.h(x) + g()\n",
             "b.py": "from .c import K\nfrom pathlib import Path\nW = Path(__file__).with_name('worker.py')\n\ndef h(x):\n    return K * x\n", "c.py": "K = 2\n",
             "late.py": "import json\nfrom pathlib import Path\n\ndef g():\n    return json.loads(Path(__file__).with_name('table.json').read_text())['v']\n",
             "worker.py": "print(1)\n", "table.json": '{"v": 5}', "alone.py": "X = 1\n", "typed.py": "Y = 1\n"}
    texts["a.py"] = "from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from pkg_dt5 import typed\n" + texts["a.py"]
    for k, v in texts.items():
        (pkg / k).write_text(v)

    def key(more: str = "") -> dict[str, str]:
        for f in pkg.glob("*"):
            if f.is_file():
                os.utime(f, (1e9, 1e9))                                                                 # long before any process
        code = f"import json, sys\nsys.path[:0] = [{str(tmp_path)!r}, {SRC!r}]\n{more}\nfrom toporlogy.core.code_digest import code_of\n" \
            "from pkg_dt5.a import f\nprint(json.dumps(code_of(f)))"
        p = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True, check=True)
        return dict(json.loads(p.stdout.splitlines()[-1]))
    first = key()
    assert first == key() and {"code of f", "pkg_dt5.b", "pkg_dt5.c", "pkg_dt5.late", "pkg_dt5.worker", "pkg_dt5/table.json", "python"} <= set(first)
    assert not {"pkg_dt5.alone", "pkg_dt5.typed"} & set(first)
    for k, seen in (("a.py", True), ("b.py", True), ("c.py", True), ("late.py", True), ("worker.py", True), ("table.json", True), ("alone.py", False),
                    ("typed.py", False)):
        (pkg / k).write_text(texts[k].replace("g()\n", "g() + 0\n") if k == "a.py" else texts[k] + ("# more\n" if k.endswith(".py") else "\n"))
        now = key()
        assert (now != first) == seen, k
        (pkg / k).write_text(texts[k])
    (pkg / "a.py").write_text(texts["a.py"] + "# another comment\n")                       # of the function itself the code counts
    assert key() == first
    late = key(f"import os; p = {str(pkg / 'c.py')!r}\nimport toporlogy.core.code_digest\nos.utime(p)")
    assert "edited while process" in late["pkg_dt5.c"] and late["code of f"] == first["code of f"]

    f, g = (lambda x: x + 1), (lambda x: x + 2)
    assert code_of(f) != code_of(g)                                                                         # both in one line
    space: dict[str, Any] = {"__name__": "a_script"}
    exec("def p(x):\n    return x + 1\n", space)                                                                      # noqa: S102
    other: dict[str, Any] = {"__name__": "a_script"}
    exec("def p(x):\n    # a comment\n\n    return x + 1\n", other)                                                   # noqa: S102
    assert code_of(space["p"]) == code_of(other["p"])
    space["E"] = 5.0
    exec("def p(x):\n    return x + E\n", space)                                                                      # noqa: S102
    before = code_of(space["p"])
    space["E"] = 6.0
    assert code_of(space["p"]) != before                                                   # the same function, another constant
    assert code_of(functools.partial(mixed, 1)) != code_of(functools.partial(mixed, 2))


class Odd:
    pass


ODD = Odd()


def test_dt6_hidden(tmp_path: Path) -> None:
    t = DigitalThread(tmp_path)
    t.step("bad", lambda: str(ODD))
    with pytest.raises(HiddenInput, match="ODD"):
        t.run("bad")
    t = DigitalThread(tmp_path)
    t.step("lot", lambda: float(np.random.random()))                                                               # noqa: NPY002
    t.step("seed", lambda: float(np.random.default_rng(3).random()))
    assert not t.again("lot") and t.again("seed")
    t.step("object", lambda: Odd())
    with pytest.raises(CannotKeep, match="object: .*Odd.*keep=False"):
        t.run("object")
    t.step("object", lambda: Odd(), keep=False)
    t.step("after", lambda object: type(object).__name__)
    assert t.run("after") == "Odd" and t.counted["object"] == 2
    n = DigitalThread(tmp_path)
    n.step("object", lambda: Odd(), keep=False)
    n.step("after", lambda object: type(object).__name__)
    with pytest.raises(KeyError, match="nothing"):
        n.run("nothing")


def test_dt7_damage(tmp_path: Path) -> None:
    rng = np.random.default_rng(7)

    def build() -> DigitalThread:
        t = DigitalThread(tmp_path)
        t.given("n", 50)
        t.step("a", lambda n: {"x": np.arange(n) ** 2, "y": np.ones(n)})
        t.step("b", lambda a: float(a["x"].sum() + a["y"].sum()))
        return t
    right = build().run("b")
    noticed = 0
    for k in range(30):
        t = build()
        entries = sorted((p.parent for p in tmp_path.glob("??/*/record.json")), key=lambda q: json.loads((q / "record.json").read_text())["step"])
        at = entries[k % 2]
        files = sorted(at.iterdir())
        f = files[int(rng.integers(0, len(files)))]
        b = bytearray(f.read_bytes())
        how = k % 4
        if how == 0:
            b[int(rng.integers(0, len(b)))] ^= 1 << int(rng.integers(0, 8))
            f.write_bytes(b)
        elif how == 1:
            f.unlink()
        elif how == 2:
            f.write_bytes(b[:len(b) // 2])
        else:
            f.write_text("something else")
        if k % 2 == 0:                                                                          # b is right, a has to be read
            t.step("b", lambda a: float(a["x"].sum() + a["y"].sum() + 0 * len(a)))
        assert t.run("b") == right and np.array_equal(t.run("a")["x"], np.arange(50) ** 2), (k, how, f.name)
        noticed += "ab"[k % 2] in t.counted
    print("DT7 noticed", noticed, "of 30")
    assert noticed == 30
    assert not list(tmp_path.glob("??/.new*"))


def test_dt8_files(tmp_path: Path) -> None:
    a = tmp_path / "in" / "a.txt"
    a.parent.mkdir()
    a.write_text("12")

    def ask(p: Path) -> DigitalThread:
        t = DigitalThread(tmp_path / "store")
        t.file("f", p)
        t.step("n", lambda f: int(f.read_text()))
        return t
    assert ask(a).run("n") == 12
    os.utime(a, (1e9, 1e9))
    assert ask(a).state()["n"].true
    b = tmp_path / "other" / "a.txt"
    b.parent.mkdir()
    shutil.copy(a, b)
    assert ask(b).state()["n"].true
    c = tmp_path / "other" / "c.txt"
    shutil.copy(a, c)
    assert not ask(c).state()["n"].true
    t = ask(a)
    a.write_text("13")                                                                      # after it was given to the thread
    assert not t.state()["n"].true and "sha256" in t.state()["n"].why[0] and t.run("n") == 13


def test_dt9_processes_together(tmp_path: Path) -> None:
    code = textwrap.dedent("""
        import sys, time
        import numpy as np
        from toporlogy.workflow.thread import DigitalThread
        t = DigitalThread(sys.argv[1])
        t.given("n", 200)
        for i in range(12):
            t.step(f"s{i}", (lambda q, i=i: {"v": np.sort(np.cos(q["v"] + i))}) if i else (lambda n: {"v": np.arange(n) * 1.0}),
                   **({"q": f"s{i - 1}"} if i else {}))
        print(repr(float(t.run("s11")["v"].sum())))
        """)
    p = [subprocess.Popen([sys.executable, "-c", code, str(tmp_path)], stdout=subprocess.PIPE, text=True,
                          env={**os.environ, "PYTHONPATH": SRC, "OMP_NUM_THREADS": "1"}) for _ in range(4)]
    said = {q.communicate(timeout=300)[0].strip() for q in p}
    assert len(said) == 1 and all(q.returncode == 0 for q in p)
    store = ResultStore(tmp_path)
    r = list(store.records())
    assert len(r) == 12 and not list(tmp_path.glob("??/.new*"))
    size = store.size()
    assert store.trim(size) == 0 and store.trim(size // 2) >= 4 and store.size() <= size // 2


def test_dt10_a_store_from_somebody_else(tmp_path: Path) -> None:
    from toporlogy.workflow import thread as module
    blob = tmp_path / "0.bin"
    np.save(tmp_path / "x.npy", np.array([ODD, None], dtype=object), allow_pickle=True)
    blob.write_bytes((tmp_path / "x.npy").read_bytes())
    for node, error in (({"~": "dataclass", "of": "os:system", "v": {"command": "touch /tmp/x"}}, CannotKeep),
                        ({"~": "dataclass", "of": "toporlogy.core.digest:digest", "v": {}}, CannotKeep),
                        ({"~": "dataclass", "of": "toporlogy.workflow.thread:shutil.rmtree", "v": {}}, CannotKeep),
                        ({"~": "dataclass", "of": "toporlogy.workflow.thread:Path", "v": {}}, CannotKeep), ({"~": "array", "v": 0}, ValueError)):
        with pytest.raises(error):
            module._read(node, lambda i: blob)
