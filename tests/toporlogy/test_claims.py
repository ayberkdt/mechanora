"""The chain behind each main claim, the state derived from it, and the export to YKN
(docs/foundations/prereg/SB6_traceability.md, TR1-TR12)."""
from __future__ import annotations

import ast
import dataclasses
import json
import re
import subprocess
import sys
import textwrap
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

from toporlogy.configuration import claims as C
from toporlogy.configuration import ykn as Y

REPO = Path(__file__).resolve().parents[2]
CLAIM = {c.id: c for c in C.CLAIMS}


def run_of(outcome: str = "passed", **other: str) -> dict[str, Any]:
    """A confirmed run of the code at hand in which every test of the claims had ``outcome``."""
    return {"schema": 1, "runs": [{"date": "2026-12-24"}],
            "modules": {m: {"digest": C.module_digest(m), "rev": 1} for c in C.CLAIMS for m in c.modules()},
            "tests": {n: {"digest": C.test_digest(n, REPO), "rev": 1, "outcome": other.get(n, outcome)}
                      for c in C.CLAIMS for n in c.nodes()}}


# ---------------------------------------------------------------------------------------------- TR1, TR2: the chain
def test_tr1_there_are_ten_claims() -> None:
    assert len(CLAIM) == len(C.CLAIMS) >= 10
    fields = {f.name for t in (C.Claim, C.Evidence, C.Source) for f in dataclasses.fields(t)}
    assert not {f for f in fields if re.fullmatch(".*(verif|valid|status).*|state", f)}, "a state is never written down"


@pytest.mark.parametrize("name", list(CLAIM))
def test_tr1_the_chain_is_complete(name: str) -> None:
    assert C.chain_defects(CLAIM[name], REPO) == []


def _evidence(**change: Any) -> Callable[[C.Claim], C.Claim]:
    return lambda c: dataclasses.replace(c, evidence=(dataclasses.replace(c.evidence[0], **change), *c.evidence[1:]))


FAULTS: dict[str, tuple[Callable[[C.Claim], C.Claim], str]] = {
    "no equation": (lambda c: dataclasses.replace(c, equation=""), "no equation"),
    "no scope": (lambda c: dataclasses.replace(c, scope=""), "no scope"),
    "no assumption": (lambda c: dataclasses.replace(c, assumptions=()), "no assumptions"),
    "no code": (lambda c: dataclasses.replace(c, code=()), "no code"),
    "no evidence": (lambda c: dataclasses.replace(c, evidence=()), "no evidence"),
    "unknown source": (lambda c: dataclasses.replace(c, sources=(C.Source("nobody_1900"),)), "not in the bibliogr"),
    "unknown assumption": (lambda c: dataclasses.replace(c, assumptions=("all is well",)), "'all is well' is not in"),
    "module gone": (lambda c: dataclasses.replace(c, code=("toporlogy.core.nothing",)), "does not exist"),
    "name gone": (lambda c: dataclasses.replace(c, code=("toporlogy.core.larc04:LaRC05",)), "does not exist"),
    "own comparisons only": (lambda c: dataclasses.replace(c, evidence=tuple(
        dataclasses.replace(e, kind="internal_oracle") for e in c.evidence)), "outside the library's own code"),
    "number not in the record": (_evidence(number="4.5e-16"), "does not print 4.5e-16"),
    "part of a number": (_evidence(number="4.4e-1"), "does not print 4.4e-1"),
    "record gone": (_evidence(record="docs/nothing.md"), "record docs/nothing.md does not exist"),
    "test gone": (_evidence(test="tests/toporlogy/test_larc04.py::test_nothing"), "test_nothing does not exist"),
    "gap": (lambda c: dataclasses.replace(c, gaps=("the source is lost",)), "gap: the source is lost")}


@pytest.mark.parametrize("name", list(FAULTS))
def test_tr2_a_missing_link_is_seen(name: str) -> None:
    change, message = FAULTS[name]
    broken = change(CLAIM["larc04"])
    assert any(message in d for d in C.chain_defects(broken, REPO)), C.chain_defects(broken, REPO)
    state = C.claim_state(broken, run_of(), REPO)
    assert state.name == "incomplete" and C.label(state) == "NOT VERIFIED"


# ---------------------------------------------------------------------------------------------- TR3: the state
def test_tr3_grounded_only_after_a_run_of_this_code() -> None:
    for c in C.CLAIMS:
        s = C.claim_state(c, run_of(), REPO)
        assert (s.name, s.reasons, C.label(s)) == ("grounded", (), "VERIFIED in its scope")
        none = C.claim_state(c, {"schema": 1, "runs": [], "modules": {}, "tests": {}}, REPO)
        assert none.name == "incomplete" and len(none.reasons) == len(c.modules()) + len(c.nodes())


@pytest.mark.parametrize("module", sorted({m for c in C.CLAIMS for m in c.modules()}))
def test_tr3_changed_code_makes_its_claims_stale(module: str) -> None:
    run = run_of()
    run["modules"][module]["digest"] = "0" * 16
    for c in C.CLAIMS:
        s = C.claim_state(c, run, REPO)
        assert s.name == ("stale" if module in c.modules() else "grounded"), c.id
        assert (C.label(s) == "NOT VERIFIED") == (module in c.modules())


@pytest.mark.parametrize("outcome", ["failed", "skipped", "expected failure", "not run"])
def test_tr3_a_test_that_did_not_pass_opens_the_claim(outcome: str) -> None:
    for c in C.CLAIMS:
        node = c.nodes()[-1]
        s = C.claim_state(c, run_of(**{node: outcome}), REPO)
        assert s.name == "incomplete" and s.reasons == (f"{node}: {outcome}",)


def test_tr3_a_changed_test_makes_the_claim_stale() -> None:
    c, run = CLAIM["larc04"], run_of()
    run["tests"][c.nodes()[0]]["digest"] = "0" * 16
    assert C.claim_state(c, run, REPO).name == "stale"
    assert C.claim_state(c, run, None).name == "grounded"           # an installed copy has no tests to look at


# ---------------------------------------------------------------------------------------------- TR4: digests
SAMPLE = '''"""Module."""
import math


def area(r):
    """Of a circle."""
    # the usual formula
    return math.pi * r ** 2      # m^2


def text(r):
    return f"{area(r):.3f} m^2, r = {r!r}"
'''


def test_tr4_digest_of_source() -> None:
    base = C.source_digest(SAMPLE)
    same = {"comment": SAMPLE.replace("# the usual formula", "# another remark"),
            "no comment": SAMPLE.replace("      # m^2", ""),
            "documentation": SAMPLE.replace("Of a circle.", "Of a circle of radius r.\n\n    More.\n    "),
            "blank lines": SAMPLE.replace("\n\n\n", "\n\n\n\n"), "line ends": SAMPLE.replace("\n", "\r\n")}
    for name, s in same.items():
        assert C.source_digest(s) == base, name
    for a, b in (("** 2", "** 3"), ("math.pi", "3.14"), (".3f", ".4f"), ("def area(r)", "def area(r, *, k=1)")):
        assert C.source_digest(SAMPLE.replace(a, b)) != base, a
    assert base == "2b456c4796144629"             # the same under every version of Python and on every system


# ---------------------------------------------------------------------------------------------- TR5: reports of pytest
def test_tr5_outcomes_from_a_report(tmp_path: Path) -> None:
    d = tmp_path / "tests" / "toporlogy"
    d.mkdir(parents=True)
    (d / "test_sample.py").write_text(textwrap.dedent('''
        import pytest
        @pytest.mark.parametrize("name", ["a b", "T10, yielding", "-1.5"])
        def test_ok(name): pass
        def test_bad(): assert False
        def test_error(missing_fixture): pass
        def test_left_out(): getattr(pytest, "skip")("no")
        @pytest.mark.xfail(strict=True)
        def test_known(): assert False
        '''), encoding="utf-8")
    report = tmp_path / "run.xml"
    subprocess.run([sys.executable, "-m", "pytest", "tests", "-q", "-p", "no:cacheprovider", f"--junitxml={report}"],
                   cwd=tmp_path, capture_output=True, timeout=120)
    out, facts = C._outcomes(report)
    f = "tests/toporlogy/test_sample.py::"
    assert out == {f + "test_ok[a b]": "passed", f + "test_ok[T10, yielding]": "passed", f + "test_ok[-1.5]": "passed",
                   f + "test_bad": "failed", f + "test_error": "failed", f + "test_left_out": "skipped",
                   f + "test_known": "expected failure"}
    assert re.fullmatch(r"20\d\d-\d\d-\d\d", facts["date"])


def _report(path: Path, outcomes: dict[str, str]) -> Path:
    tag = {"passed": "", "failed": "<failure/>", "skipped": '<skipped type="pytest.skip"/>',
           "expected failure": '<skipped type="pytest.xfail"/>'}
    rows = []
    for node, o in outcomes.items():
        file, name = node.split("::")
        rows.append(f'<testcase classname="{file[:-3].replace("/", ".")}" name="{name}">{tag[o]}</testcase>')
    path.write_text('<testsuites><testsuite timestamp="2026-12-24T07:00:00"><properties><property name="python" '
                    f'value="3.13.1"/></properties>{"".join(rows)}</testsuite></testsuites>', encoding="utf-8")
    return path


def test_tr6_confirmation(tmp_path: Path) -> None:
    c = CLAIM["larc04"]
    a, b, z = c.nodes()
    empty: dict[str, Any] = {"schema": 1, "runs": [], "modules": {}, "tests": {}}
    one = _report(tmp_path / "1.xml", {a: "passed", b: "skipped"})
    two = _report(tmp_path / "2.xml", {b: "passed", z: "passed"})
    r = C.confirm([one, two], REPO, [c], empty)
    assert {n: (t["outcome"], t["rev"], t["run"]) for n, t in r["tests"].items()} == \
        {a: ("passed", 1, 0), b: ("passed", 1, 1), z: ("passed", 1, 1)}
    assert r["runs"] == [{"date": "2026-12-24", "python": "3.13.1"}] * 2 and C.claim_state(c, r, REPO).name == "grounded"
    bad = _report(tmp_path / "3.xml", {b: "failed"})
    assert C.confirm([one, two, bad], REPO, [c], empty)["tests"][b]["outcome"] == "failed"
    assert C.confirm([one], REPO, [c], empty)["tests"][z]["outcome"] == "not run"
    plain = dataclasses.replace(c, evidence=(C.Evidence("tests/toporlogy/test_larc04.py::test_of_many", "analytic", "", "", ""),))
    many = "tests/toporlogy/test_larc04.py::test_of_many"                      # named without cases: all of them count
    for outcomes, word in ((("passed", "passed"), "passed"), (("passed", "failed"), "failed"), (
            ("passed", "expected failure"), "expected failure"), (("skipped", "passed"), "skipped")):
        cases = _report(tmp_path / "4.xml", {f"{many}[{i}]": o for i, o in enumerate(outcomes)})
        assert C.confirm([cases], REPO, [plain], empty)["tests"][many]["outcome"] == word
    r["modules"]["toporlogy.core.larc04"]["digest"] = "0" * 16                  # the code of an earlier run was another one
    again = C.confirm([one, two], REPO, [c], r)
    assert again["modules"]["toporlogy.core.larc04"]["rev"] == 2 and again["tests"][a]["rev"] == 1


# ---------------------------------------------------------------------------------------------- TR7: every citation
def test_tr7_every_decorated_object_is_exported() -> None:
    static = {}
    for p in (REPO / "src" / "toporlogy").rglob("*.py"):
        module = ".".join(p.relative_to(REPO / "src").with_suffix("").parts).removesuffix(".__init__")

        def walk(node: Any, prefix: str) -> None:
            for x in getattr(node, "body", []):
                if isinstance(x, ast.FunctionDef | ast.ClassDef):
                    keys = [a.value for d in x.decorator_list if isinstance(d, ast.Call)
                            and getattr(d.func, "id", getattr(d.func, "attr", "")) == "cite" for a in d.args
                            if isinstance(a, ast.Constant)]
                    if keys:
                        static[f"{prefix}.{x.name}"] = set(keys)
                    walk(x, f"{prefix}.{x.name}")
        walk(ast.parse(p.read_text(encoding="utf-8")), module)
    found = {c.name: set(c.keys) for c in Y.citations()}
    assert len(static) >= 98
    assert {k: v for k, v in found.items() if k in static} == static
    notes = {n["statement"].split(":")[0]: n for n in Y.ykn_notes(run_of(), REPO) if n["id"].startswith("toporlogy.cited.")}
    assert set(static) <= set(notes)
    for name, keys in static.items():
        want = {f"toporlogy.source.{k if k[0].isalpha() else 'n' + k}" for k in keys}         # an id starts with a letter
        assert {u.split("@")[0] for u in notes[name]["uses"]} == want


# ---------------------------------------------------------------------------------------------- TR8, TR9: notes
ID = re.compile(r"[a-z][a-z0-9_]*(\.[a-z][a-z0-9_]*){1,5}")


def _situations() -> dict[str, dict[str, Any]]:
    changed, failed = run_of(), run_of(**{CLAIM["finite_j2"].nodes()[0]: "failed"})
    changed["modules"]["toporlogy.fem.mesh.open_hole"]["digest"] = "0" * 16
    test = run_of()
    test["tests"][CLAIM["larc04"].nodes()[1]]["digest"] = "0" * 16
    both = run_of(**{CLAIM["finite_j2"].nodes()[0]: "skipped"})
    both["modules"]["toporlogy.core.spectral"]["digest"] = "0" * 16
    nothing = {"schema": 1, "runs": [], "modules": {}, "tests": {}}
    return {"all passed": run_of(), "code changed": changed, "a test failed": failed, "a test changed": test,
            "both": both, "never run": nothing}


@pytest.mark.parametrize("situation", list(_situations()))
def test_tr8_the_notes_obey_the_rules_of_ykn(situation: str) -> None:
    notes = Y.ykn_notes(_situations()[situation], REPO)
    keys = {f"{n['id']}@{n['rev']}" for n in notes}
    assert len(keys) == len(notes)
    kinds = {}
    for n in notes:
        kinds[f"{n['id']}@{n['rev']}"] = n["kind"]
        assert ID.fullmatch(n["id"]) and len(n["id"]) <= 128 and 0 < len(n["statement"]) <= 4000
        assert set(n) <= {"id", "kind", "rev", "statement", "uses", "gaps", "basis", "sources"}
        assert (n["kind"] == "axiom") == ("basis" in n) and not (n["kind"] in ("result", "method") and not n.get("uses"))
        assert n.get("basis") != "source" or all(re.fullmatch(r"REF(-[A-Z0-9]+)+", s) for s in n["sources"])
        assert set(n.get("uses", [])) <= keys and len(n.get("uses", [])) <= 64
    uses = {f"{n['id']}@{n['rev']}": n.get("uses", []) for n in notes}
    done: set[str] = set()
    while len(done) < len(uses):                                                          # no cycle: it empties
        ready = {k for k, u in uses.items() if k not in done and set(u) <= done}
        assert ready
        done |= ready


@pytest.mark.ykn
@pytest.mark.parametrize("situation", list(_situations()))
def test_tr9_ykn_derives_the_same_states(situation: str, tmp_path: Path) -> None:
    memory = pytest.importorskip("ykn.memory.notes")
    run = _situations()[situation]
    notes = Y.ykn_notes(run, REPO)
    assert memory.find_defects(notes) == []
    store = memory.NoteStore(notes)
    ours = {c.id: C.claim_state(c, run, REPO).name for c in C.CLAIMS}
    assert {i: store.standing(f"toporlogy.claim.{i}")[0] for i in ours} == ours
    count = Y.write_ykn(tmp_path / "notes", notes)
    p = subprocess.run([sys.executable, "-m", "ykn", "check", "--store", str(tmp_path / "notes")], capture_output=True,
                       text=True, timeout=120)
    assert p.returncode == 0 and f"{count} note(s), 0 defect(s)" in p.stdout, p.stdout + p.stderr


def test_tr10_files_and_refusal(tmp_path: Path) -> None:
    notes = Y.ykn_notes(run_of(), REPO, cited=[])
    assert Y.write_ykn(tmp_path / "n", notes) == len(notes) == len(list((tmp_path / "n").iterdir()))
    text = (tmp_path / "n" / "toporlogy.claim.larc04@1.md").read_text(encoding="utf-8")
    head = json.loads(text.split("---\n")[1])
    assert head["kind"] == "result" and "gaps" not in head
    assert Y.write_ykn(tmp_path / "n", notes[:5]) == 5 == len(list((tmp_path / "n").iterdir()))
    (tmp_path / "n" / "mine.md").write_text("x", encoding="utf-8")
    with pytest.raises(ValueError, match="mine.md"):
        Y.write_ykn(tmp_path / "n", notes)


# ---------------------------------------------------------------------------------------------- TR11, TR12: what is shipped
def test_tr11_the_command(capsys: pytest.CaptureFixture[str], tmp_path: Path) -> None:
    from toporlogy.execution.cli import main
    assert main(["evidence"]) == 0
    text = capsys.readouterr().out
    assert all(i in text for i in CLAIM)
    assert main(["evidence", "open_hole_strength"]) == 0
    text = capsys.readouterr().out
    assert "SB5_measured_data.md" in text and "not shown" in text and "Camanho" in text
    assert main(["evidence", "Chaboche"]) == 0 and "chaboche_update" in capsys.readouterr().out
    assert main(["evidence", "flaw_strength"]) == 0 and "Waddoups" in capsys.readouterr().out
    assert main(["evidence", "warp_drive"]) == 1 and "NOT VERIFIED" in capsys.readouterr().out
    assert main(["evidence", "--ykn", str(tmp_path / "y")]) == 0 and len(list((tmp_path / "y").iterdir())) > 250


def test_tr12_the_table_shows_the_state_of_this_code() -> None:
    run = C.confirmed_run()
    assert set(run["modules"]) == {m for c in C.CLAIMS for m in c.modules()}, "run --confirm again"
    assert set(run["tests"]) == {n for c in C.CLAIMS for n in c.nodes()}, "run --confirm again"
    hint = "is stale: python -m toporlogy.configuration.claims --write docs (says NOT VERIFIED until --confirm)"
    docs = REPO / "docs"
    assert (docs / "vv_iddialar.md").read_text(encoding="utf-8") == C.render_claims(run, REPO), f"vv_iddialar.md {hint}"
    assert json.loads((docs / "vv_iddialar.json").read_text(encoding="utf-8")) == json.loads(
        json.dumps(C.claims_dict(run, REPO))), f"vv_iddialar.json {hint}"
