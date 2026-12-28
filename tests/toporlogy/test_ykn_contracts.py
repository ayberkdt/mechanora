"""GA11: claims as contracts for YKN, the theories behind reference values, and the evidence behind a calculation
(docs/foundations/prereg/GA11_ykn.md). YK8 is a run of ``ykn test``, not a test function."""
from __future__ import annotations

import importlib
import inspect
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest
import yaml
from _pipe import hot, lame, quarter

from toporlogy.configuration import claims as C
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.ykn_contracts import (
    citation_contracts,
    claim_marks,
    method_contracts,
    reference_store,
    write_contracts,
)
from toporlogy.core.rigid_motion import spin_verdict
from toporlogy.execution import analyse as A
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.recovery import recover_stress

ROOT = Path(__file__).resolve().parents[2]
SCIENCE = ROOT / "science"


def test_yk1_files_are_up_to_date():
    """After a change of the claims: ``python -m toporlogy.configuration.ykn_contracts --write science``."""
    assert write_contracts(SCIENCE, write=False) == []


def test_yk2_marks_and_scopes():
    marks, contracts = claim_marks(), method_contracts()
    assert len(contracts) == len(C.CLAIMS)
    for c in C.CLAIMS:
        spec = contracts[f"{c.id}.method.json"]
        [required] = spec["required_claims"]
        own = [(node, how) for node, all_ in marks.items() for claim, how in all_ if claim == required["claim_id"]]
        assert sorted(n for n, _ in own) == sorted(c.nodes()), c.id                                    # one mark each
        assert [how["scope"]["check"]["set"] for n, how in own] == [[n.rsplit("/", 1)[-1]] for n, _ in own]
        assert sorted(required["scope"]["check"]["set"]) == sorted(n.rsplit("/", 1)[-1] for n in c.nodes())
        need = required["requirement"]
        assert {how["kind"] for _, how in own} == {q["kind"] for q in need.get("any_of", [need])}
        symbols = [q["symbol"] for q in spec["implementations"]]
        assert 1 <= len(symbols) <= 32 and len(set(symbols)) == len(symbols), c.id
        for s in symbols:
            module = max((m for m in c.modules() if s.startswith(m + ".")), key=len)
            obj = importlib.import_module(module)
            for name in s[len(module) + 1:].split("."):
                obj = inspect.getattr_static(obj, name)
            assert inspect.isfunction(getattr(obj, "__func__", obj)), s


def test_yk3_bibliography():
    store = reference_store()
    for what in (lambda r: r["reference_id"], lambda r: r["identifiers"].get("doi", r["reference_id"]).lower(),
                 lambda r: (r["title"].lower(), r["year"])):
        names = [what(r) for r in store]
        assert sorted(names) == sorted(set(names)), {n for n in names if names.count(n) > 1}
    ids = {r["reference_id"] for r in store}
    assert all(q["reference_id"] in ids for m in method_contracts().values() for q in m["citations"])


def ykn(*args, cwd, code=0):
    r = subprocess.run([sys.executable, "-m", "ykn", *args], cwd=cwd, capture_output=True, text=True, check=False)
    assert r.returncode == code, r.stdout + r.stderr
    return r.stdout


@pytest.mark.ykn
def test_yk4_ykn_reads_everything(tmp_path):
    pytest.importorskip("ykn")
    from ykn.theory.document import load
    said = ykn("catalog", "build", "--output", str(tmp_path / "catalog.json"), cwd=ROOT)
    assert f"{len(C.CLAIMS) + len(citation_contracts())} method(s)" in said and "0 diagnostic(s)" in said, said
    files = sorted((SCIENCE / "theories").glob("*.theory.toml"))
    assert len(files) >= 3 and all(load(f).results for f in files)


MINI = '''
def square(x):
    return x * x


def error(n):
    return square(1.0 / n)
'''
MINI_TESTS = '''
import pytest
from mini import error, square
from ykn.evidence.pytest_plugin import observe_order


@pytest.mark.parametrize("x", [2, 3])
def test_square(x):
    assert square(x) == x + x * (x - 1)


def test_order():
    observe_order([(1 / n, error(n)) for n in (4, 8, 16)], formal_order=2, tolerance=0.1)
'''
MINI_CONFTEST = '''
import json
from pathlib import Path

import pytest


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    marks = json.loads(Path(__file__).with_name("marks.json").read_text())
    for i in items:
        for claim, how in marks.get(i.nodeid, ()):
            i.add_marker(pytest.mark.ykn_claim(claim, **how))
'''
MINI_PROJECT = '''
[project]
name = "mini"
version = "0"
[tool.pytest.ini_options]
pythonpath = ["src"]
testpaths = ["tests"]
[tool.ykn]
roots = ["src"]
static-dependencies = true
sidecars = ["science/claims/*.method.json"]
references = ["science/references.json"]
'''


@pytest.mark.ykn
def test_yk4_from_a_claim_to_a_verdict(tmp_path, monkeypatch):
    """A project of one claim: shown; open after a change of the code; contradicted by a wrong result; shown again."""
    pytest.importorskip("ykn")
    code = tmp_path / "src" / "mini.py"
    for name, text in {"src/mini.py": MINI, "tests/test_mini.py": MINI_TESTS, "tests/conftest.py": MINI_CONFTEST,
                       "pyproject.toml": MINI_PROJECT}.items():
        (tmp_path / name).parent.mkdir(exist_ok=True)
        (tmp_path / name).write_text(text, encoding="utf-8")
    claim = C.Claim("squares", "Squares are right.", "y = x^2", "README.md", ("x is a number",), ("mini:square", "mini:error"),
                    (C.Evidence("tests/test_mini.py::test_square", "analytic", "exact", "0", "README.md", ("2", "3")),
                     C.Evidence("tests/test_mini.py::test_order", "analytic", "order", "2.0", "README.md", study="order")),
                    "two numbers", "all others")
    monkeypatch.syspath_prepend(str(tmp_path / "src"))
    assert write_contracts(tmp_path / "science", [claim]) == ["claims/squares.method.json", "references.json"]
    (tmp_path / "tests" / "marks.json").write_text(json.dumps(claim_marks([claim])))

    def verdict(code=0):
        said = ykn("test", "--json", cwd=tmp_path, code=code).strip().split("\n")[-1]
        return json.loads(said)["support"]
    assert verdict() == {"supported": 1}
    code.write_text(MINI.replace("x * x", "x * x + (x == 3)"))
    assert "3 uncovered" in ykn("verification", "coverage", cwd=tmp_path)                 # what was shown is no longer
    assert verdict(code=1) == {"contradicted": 1}
    code.write_text(MINI.replace("x * x", "x ** 2"))
    assert verdict() == {"supported": 1}


# ---------------------------------------------------------------------------------------------- theories
def right_side(theory, result):
    """The right side of a result of a theory as a function of its quantities."""
    data = tomllib.loads((SCIENCE / "theories" / f"{theory}.theory.toml").read_text(encoding="utf-8"))
    left, right = data["results"][result]["says"].split(" = ")
    assert not re.search(r"[^\w\s.+*/()^'-]", right)
    program = compile(right.replace("^", "**"), result, "eval")
    return left, lambda **q: eval(program, {"__builtins__": {}}, q)                                       # noqa: S307


def slope(f, r, h=1e-4):
    """Derivative by differences of fourth order."""
    return (8 * (f(r + h) - f(r - h)) - (f(r + 2 * h) - f(r - 2 * h))) / (12 * h)


def test_yk5_formulas_of_the_pipe():
    a, b, E, nu, al, k, T = 1.0, 2.0, 200e3, 0.3, 1.2e-5, 40.0, 100.0
    r = np.linspace(1.05, 1.95, 19)

    def cold(q):
        s = lame(a, b, nu)[2](np.stack([q, 0 * q], axis=-1))
        return s[..., 0], s[..., 1]
    assert right_side("thick_pipe", "sum") [0] == "(sr + st)'" and right_side("thick_pipe", "sum")[1]() == 0
    assert np.abs(slope(lambda q: sum(cold(q)), r)).max() < 1e-9
    assert np.abs(slope(lambda q: q * q * (cold(q)[1] - cold(q)[0]), r)).max() < 1e-9
    assert np.abs(cold(np.array([a, b]))[0] - [-1.0, 0.0]).max() < 1e-12                       # the pressure inside

    def warm(q):
        return hot(q, a, b, T, E, nu, al)
    q = k * T / (r * np.log(b / a))                                                           # heat flux outwards
    left, want = right_side("thick_pipe", "hot")
    assert left == "(1 - nu)*(sr + st)'"
    want = want(c=1.0, E=E, al=al, q=q, k=k)
    assert np.abs((1 - nu) * slope(lambda q: sum(warm(q)), r) / want - 1).max() < 1e-9
    assert np.abs(r * slope(lambda q: warm(q)[0], r) - (warm(r)[1] - warm(r)[0])).max() < 1e-9 * np.abs(warm(r)[1]).max()
    assert np.abs(warm(np.array([a, b]))[0]).max() < 1e-9                                      # no pressure


def test_yk5_elements_follow_the_theory():
    a, b, E, nu, al, k, T, rho, w = 1.0, 2.0, 200e3, 0.3, 1.2e-5, 40.0, 100.0, 7.85e-9, 1000.0
    mesh = mesh_outline(quarter(), 1.0 / 16.0, "T6", layers=0.0)
    low = mesh.node_sets["low"]
    r = mesh.points[low, 0]

    def model():
        return ElasticModel(mesh, Elastic(E=E, nu=nu, rho=rho, alpha=al), plane="strain").fix("low", "y").fix("side", "x")

    def change(m):
        s = recover_stress(m.solve()).nodal()[low]
        total = s[:, 0] + s[:, 1]
        return total - total[np.argmin(r)]
    _, f = right_side("thick_pipe", "hot")
    h = HeatModel(mesh, k).held("inner", T).held("outer", 0.0).solve()
    want = f(c=1.0, E=E, al=al, q=k * T / np.log(b / a), k=k) * np.log(r / a) / (1 - nu)       # q ~ 1/r, integrated
    assert np.abs(change(model().temperature(h.T)) - want).max() < 0.01 * np.abs(want).max()
    _, f = right_side("thick_pipe", "turning")
    want = f(c=1.0, rho=rho, w=w, r=1.0) * (r * r - a * a) / 2 / (1 - nu)
    assert np.abs(change(model().spin(w)) - want).max() < 0.01 * np.abs(want).max()


def test_yk6_growth_of_a_wobble():
    left, f = right_side("free_rotation", "wobble")
    assert left == "w2''"
    rng = np.random.default_rng(11)
    for _ in range(50):
        J = np.sort(rng.uniform(1.0, 1.9, 3))                                  # the largest is below the sum of the others
        for axis in range(3):
            J2, J3 = np.delete(J, axis)
            s2 = f(W=1.0, J1=J[axis], J2=J2, J3=J3, w2=1.0)
            v = spin_verdict(np.diag(J), axis)
            assert v.growth ** 2 - v.nutation ** 2 == pytest.approx(s2, rel=1e-12)


# ---------------------------------------------------------------------------------------------- evidence of a calculation
PLANE = {"name": "plane", "part": {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [4, 1]}},
         "mesh": {"size": 0.5}, "material": {"E": 1.0, "nu": 0.3, "k": 2.0},
         "supports": [{"type": "fixed", "where": "left"}],
         "loads": {"pull": [{"type": "traction", "where": "right", "value": [1.0, 0.0]}]}}


def analysis(tmp_path, **changes):
    spec = {k: v for k, v in {**PLANE, **changes}.items() if v is not None}
    (tmp_path / "a.yaml").write_text(yaml.safe_dump(spec))
    return read_analysis(tmp_path / "a.yaml")


def everything_passed():
    modules = {m: {"digest": C.module_digest(m)} for c in C.CLAIMS for m in c.modules()}
    return {"schema": 1, "runs": [], "modules": modules,
            "tests": {n: {"outcome": "passed", "digest": ""} for c in C.CLAIMS for n in c.nodes()}}


def test_yk7_evidence_behind_a_calculation(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "confirmed_run", everything_passed)
    base = {"mesh_elements", "part_analysis", "public_benchmarks"}
    a = analysis(tmp_path)

    def ids(a, **k):
        return {e["claim"] for e in A.rests_on(a, **k)}
    assert ids(a) == base | {"drawn_meshes", "estimated_error"}
    assert ids(a, iterative=True) == base | {"drawn_meshes", "estimated_error", "large_models"}
    warm = {"boundaries": [{"type": "temperature", "where": "left", "value": 1.0},
                           {"type": "temperature", "where": "right", "value": 0.0}]}
    assert ids(analysis(tmp_path, heat=warm, loads=None, supports=None)) == {
        "drawn_meshes", "public_benchmarks", "heat_in_parts"}
    ball = {"type": "solid", "shapes": [{"type": "ball", "center": [0, 0, 0], "radius": 1.0}]}
    faces = {"part": ball, "supports": [{"type": "fixed", "where": {"z": [-1.0, -0.8]}}],
             "loads": {"weight": [{"type": "gravity", "acceleration": [0, 0, -1.0]}]},
             "material": {"E": 1.0, "nu": 0.3, "rho": 1.0}}
    assert ids(analysis(tmp_path, **faces)) == base | {"filled_solids", "estimated_error"}
    # confirmed only for exactly this code
    a = analysis(tmp_path)
    assert all(e["state"] == "VERIFIED in its scope" and not e["because"] for e in A.rests_on(a))
    outcome = A.run_analysis(a)
    assert "evidence: 5 of 5 claims" in A.describe(outcome.summary)[-1]
    old = C.module_digest

    def other(name):
        return "0" * 16 if name == "toporlogy.core.curves" else old(name)
    run = everything_passed()
    monkeypatch.setattr(A, "confirmed_run", lambda: run)
    monkeypatch.setattr(C, "module_digest", other)
    touched = {c.id for c in C.CLAIMS if "toporlogy.core.curves" in c.modules()}
    assert touched and {e["claim"] for e in A.rests_on(a) if e["because"]} == touched & ids(a)
    assert "toporlogy.core.curves is not the code" in next(e["because"][0] for e in A.rests_on(a) if e["because"])
