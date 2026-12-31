"""The geometry programme (docs/geometry_program): its tasks and its audit are data (``tasks.json``, ``audit.json``). Every
file, function, test and claim that they name exists, a class has the evidence that it needs, and what is said about a gate is
worked out from its tasks (prereg GP_G0_audit.md, GP0-1 to GP0-6).

    python tests/toporlogy/test_geometry_program.py --write     # 00, 02, 19 and the tables of 17, two JSON files
"""
from __future__ import annotations

import ast
import json
import re
import sys
from collections import Counter
from functools import cache
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DOCS = REPO / "docs" / "geometry_program"
CLASSES = {"EXISTING_VERIFIED": "there, with evidence that does not come from itself", "EXISTING_PARTIAL": "part of it is there",
           "EXISTING_UNVERIFIED": "there, without independent evidence", "MISSING": "not there",
           "ARCHITECTURAL_LIMITATION": "the present design cannot hold it", "RESEARCH_REQUIRED": "nobody has a finished method"}
DONE = "EXISTING_VERIFIED"
DECISIONS = {"PASS": "the criterion of the task is kept; a check of its records that was missed stands with the task", "PARTIAL": "works, and a criterion was missed or a part is not there",
             "FAIL": "tried and not reached"}
LEVELS = {1: "geometric identities and closed forms", 2: "another CAD kernel or another program for meshes",
          3: "mechanics: closed forms, patch tests, rates, conservation", 4: "another solver",
          5: "a whole chain on a realistic part", 6: "measurements"}
OUT = {"plan": DOCS / "00_MASTER_PLAN.md", "audit": DOCS / "02_CAPABILITY_AUDIT.md", "graph": DOCS / "dependency_graph.json",
       "matrix": DOCS / "validation_matrix.json", "levels": DOCS / "17_VERIFICATION_VALIDATION.md",
       "research": DOCS / "19_RESEARCH_OPPORTUNITIES.md"}
MARK = ("<!-- written by tests/toporlogy/test_geometry_program.py -->", "<!-- end of the written part -->")
OUTCOMES = ("held", "falsified", "not tested")
DIRECTION = {"open_problem": 60, "gap": 60, "question": 40, "contribution": 15, "here": 60, "cost": 10}
"""What a research direction has to say, and in how many letters at least."""


def load(name: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((DOCS / name).read_text(encoding="utf-8"))
    return data


@cache
def names_in(path: Path) -> frozenset[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return frozenset(n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef)))


@cache
def claims() -> frozenset[str]:
    from toporlogy.configuration.claims import CLAIMS
    return frozenset(c.id for c in CLAIMS)


def order(tasks: list[dict[str, Any]]) -> list[str]:
    """The tasks so that each comes after those that it needs; raises when they form a circle."""
    left, done = {t["id"]: set(t["needs"]) for t in tasks}, []
    while left:
        free = [i for i, n in left.items() if n <= set(done)]
        if not free:
            raise ValueError(f"a circle of tasks: {sorted(left)}")
        done += free
        for i in free:
            del left[i]
    return done


def known(where: str, r: dict[str, Any]) -> list[str]:
    """Names that do not exist."""
    out = []
    for c in r["code"]:
        mod, _, what = c.partition(":")
        path = REPO / mod if mod.startswith(("freecad/", "examples/", "tests/")) else REPO / "src" / "toporlogy" / mod
        if not path.is_file():
            out.append(f"{where}: {mod} does not exist")
        elif what and what not in names_in(path):
            out.append(f"{where}: {c} does not exist")
    out += [f"{where}: test {t} does not exist" for t in r["tests"] if not (HERE / t).is_file()]
    return out + [f"{where}: claim {c} does not exist" for c in r["claims"] if c not in claims()]


def problems(t: dict[str, Any]) -> list[str]:
    """What is wrong with the record of a task."""
    i, out = t["id"], known(t["id"], t)
    if t["before"] not in CLASSES or t["now"] not in CLASSES:
        out.append(f"{i}: unknown class")
    if len(t["accept"]) < 40 or len(t["do"]) < 20:
        out.append(f"{i}: no criterion")
    levels = {int(e["level"]) for e in t.get("evidence", [])}
    if not levels <= set(LEVELS):
        out.append(f"{i}: unknown level of evidence")
    out += [f"{i}: evidence {e['test']} does not exist" for e in t.get("evidence", []) if not (HERE / e["test"]).is_file()]
    if t["decision"] is None:
        if t["now"] != t["before"] or t["result"]:
            out.append(f"{i}: changed without a decision")
        return out
    if t["decision"] not in DECISIONS:
        out.append(f"{i}: unknown decision")
    if len(t["result"]) < 30 or not t["record"]:
        out.append(f"{i}: a decision needs a record and what was found")
    out += [f"{i}: record {s} does not exist" for s in t["record"] if not (REPO / "docs" / "foundations" / "prereg" / f"{s}.md").is_file()]
    if (t["decision"] == "PASS") != (t["now"] == DONE):
        out.append(f"{i}: {t['decision']} and {t['now']} do not go together")
    if t["decision"] == "PASS" and t["kind"] != "record" and not (t["code"] and t["tests"] and max(levels, default=0) >= 2):
        out.append(f"{i}: called verified without code, tests or evidence of level 2")
    if t["decision"] != "PASS" and not t["limits"]:
        out.append(f"{i}: not passed, and nothing says what is missing")
    return out


@cache
def missed() -> dict[str, list[tuple[str, str, str]]]:
    """Gate → (test, record, what became of it) of the registered checks that were missed: the entries of the ledger and of the register
    of closed ones whose record is named after it."""
    docs = REPO / "docs"
    entries = [(r, "open") for r in json.loads((docs / "vv_kutugu.json").read_text(encoding="utf-8"))["xfail"]]
    entries += [(r, {"fixed": "method fixed", "corrected": "check corrected", "finding": "a limit that stays"}[r["as"]])
                for r in json.loads((docs / "vv_kapanan.json").read_text(encoding="utf-8"))["closed"]]
    out: dict[str, list[tuple[str, str, str]]] = {}
    for r, how in entries:
        name = Path(r["record"]).stem
        gate = re.match(r"GP_(G\d+)", name)
        if gate:
            out.setdefault(gate[1], []).append((r["nodeid"].rpartition("::")[2], name, how))
    return out


def state(tasks: list[dict[str, Any]]) -> str:
    c = Counter(t["decision"] for t in tasks)
    if c["PASS"] == len(tasks) and not missed().get(tasks[0]["gate"]):
        return "passed"
    return "passed with limits" if c[None] == 0 else "at work" if c["PASS"] + c["PARTIAL"] + c["FAIL"] else "not begun"


def gate_report(data: dict[str, Any], g: str) -> list[str]:
    """What the programme asks of the report on a gate: counted from the tasks, and what came to light on the way."""
    own, name = [t for t in data["tasks"] if t["gate"] == g], {t["id"]: t["gate"] for t in data["tasks"]}
    said = [x for t in own for x in t["limits"]]
    lost = missed().get(g, [])
    independent = [t for t in own if t["decision"] == "PASS" and max((int(e["level"]) for e in t.get("evidence", [])), default=0) >= 2]
    after = sorted({name[t["id"]] for t in data["tasks"] for n in t["needs"] if name[n] == g and name[t["id"]] != g}, key=lambda q: list(data["gates"]).index(q))
    return ["| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |",
            "|---:|---:|---:|---:|---:|---:|---:|:---|",
            f"| {len(own)} | {sum(bool(t['decision']) for t in own)} | {len(independent)} | {sum(t['decision'] == 'PARTIAL' for t in own)} | "
            f"{sum(t['decision'] == 'FAIL' for t in own)} | {len(lost)} | {sum(not x.startswith('MISSED') for x in said)} | {', '.join(after) or 'nothing'} |", "",
            f"**Came to light on the way.** {data['found'].get(g, 'Not written yet.')}", "",
            *(["**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: "
               "[`docs/vv_kutugu.md`](../vv_kutugu.md)): "
               + "; ".join(f"`{n}` in [{r}](../foundations/prereg/{r}.md), {how}" for n, r, how in lost) + ".", ""] if lost else [])]


def plan_page(data: dict[str, Any]) -> str:
    tasks, base = data["tasks"], data["baseline"]
    L = ["# Master plan", "", "Written from `tasks.json` by `python tests/toporlogy/test_geometry_program.py --write`; the "
         "programme itself is [PROGRAM.md](PROGRAM.md). A test holds the names of code, tests, claims and records to what exists. "
         "The documents that gate G0 asks for are [01](01_ARCHITECTURE.md) (architecture), [02](02_CAPABILITY_AUDIT.md) "
         "(capabilities and debt), [04](04_CAD_INTEROPERABILITY.md) (exchange) and this page (plan).", "",
         f"Audited commit `{base['commit']}`, {base['date']}.", "", "| | |", "|:---|:---|",
         *[f"| {k} | {v} |" for k, v in base["environment"].items()], "", "## Gates", "",
         "| Gate | About | Tasks | Pass | Partial | Fail | State |", "|:---|:---|---:|---:|---:|---:|:---|"]
    for g, about in data["gates"].items():
        own = [t for t in tasks if t["gate"] == g]
        c = Counter(t["decision"] for t in own)
        L.append(f"| {g} | {about} | {len(own)} | {c['PASS']} | {c['PARTIAL']} | {c['FAIL']} | {state(own)} |")
    done = {t["id"] for t in tasks if t["decision"]}
    ready = [i for i in order(tasks) if i not in done and set({t["id"]: t for t in tasks}[i]["needs"]) <= done]
    L += ["", "PASS: " + DECISIONS["PASS"] + ". PARTIAL: " + DECISIONS["PARTIAL"] + ". FAIL: " + DECISIONS["FAIL"] + ".", "",
          "Tasks whose needs are met: " + (", ".join(ready) or "none") + ".", "", "**Regression.** " + data["regression"], ""]
    for g, about in data["gates"].items():
        L += [f"## {g}: {about}", "", *gate_report(data, g)]
        for t in (t for t in tasks if t["gate"] == g):
            L += [f"### {t['id']} {t['title']}", "", f"*Before* {t['before']} · *now* {t['now']} · *decision* {t['decision'] or 'none yet'} · "
                  f"*needs* {', '.join(t['needs']) or 'nothing'}", "", f"**To do.** {t['do']}.", "", f"**Criterion.** {t['accept']}.", ""]
            if t["decision"]:
                L += [f"**Found.** {t['result']}", ""]
                if t["limits"]:
                    L += ["**Missed or missing.**", "", *[f"* {x}" for x in t["limits"]], ""]
                L += ["Records: " + ", ".join(f"[{s}](../foundations/prereg/{s}.md)" for s in t["record"]) + ". Code: "
                      + (", ".join(f"`{c}`" for c in t["code"]) or "none") + ". Tests: " + (", ".join(f"`{x}`" for x in t["tests"]) or "none")
                      + ". Claims: " + (", ".join(f"`{x}`" for x in t["claims"]) or "none") + ".", ""]
    return "\n".join(L).rstrip("\n") + "\n"


def audit_page(data: dict[str, Any], audit: dict[str, Any]) -> str:
    tasks, items = data["tasks"], audit["items"]
    before, now = Counter(t["before"] for t in tasks), Counter(t["now"] for t in tasks)
    L = ["# Capability audit", "", "Written from `audit.json` and `tasks.json` by "
         "`python tests/toporlogy/test_geometry_program.py --write`.", "",
         f"## What there was at `{audit['commit']}`", "", audit["note"], "",
         "| | Item | Class | What there is | What there is not |", "|:---|:---|:---|:---|:---|",
         *[f"| {i['id']} | {i['item']} | {i['class']} | {i['has']} | {i['missing']} |" for i in items], "",
         "### Which kind of geometry each item holds", "", "| Kind | Items |", "|:---|:---|"]
    kinds: dict[str, list[str]] = {}
    for i in items:
        kinds.setdefault(i["kind_of_geometry"] or "none of its own", []).append(f"{i['id']} {i['item']}")
    L += [f"| {k} | {', '.join(v)} |" for k, v in sorted(kinds.items())]
    L += ["", "## What was measured", "", *[f"* {m}" for m in audit["measured"]], "", "## Technical debt", ""]
    L += [f"* **{i['item']}** ({', '.join(i['tasks'])}): {i['debt']}." for i in items if i["debt"]]
    L += ["", "## The tasks by class", "", "| Class | Meaning | Before | Now |", "|:---|:---|---:|---:|",
          *[f"| {k} | {v} | {before[k]} | {now[k]} |" for k, v in CLASSES.items()], "",
          "| Task | Title | Before | Now | Decision |", "|:---|:---|:---|:---|:---|",
          *[f"| {t['id']} | {t['title']} | {t['before']} | {t['now']} | {t['decision'] or ''} |" for t in tasks]]
    return "\n".join(L).rstrip("\n") + "\n"


def graph(data: dict[str, Any]) -> dict[str, Any]:
    tasks = {t["id"]: t for t in data["tasks"]}
    depth: dict[str, int] = {}
    for i in order(data["tasks"]):
        depth[i] = 1 + max((depth[n] for n in tasks[i]["needs"]), default=-1)
    gates = sorted({(tasks[n]["gate"], t["gate"]) for t in data["tasks"] for n in t["needs"] if tasks[n]["gate"] != t["gate"]})
    return {"written_by": "tests/toporlogy/test_geometry_program.py --write", "order": order(data["tasks"]), "depth": depth,
            "edges": [[n, t["id"]] for t in data["tasks"] for n in t["needs"]], "gates": [list(g) for g in gates]}


def matrix(data: dict[str, Any]) -> dict[str, Any]:
    rows = {t["id"]: {"title": t["title"], "decision": t["decision"],
                      "levels": {str(k): [f"{e['test']}: {e['what']}" for e in t.get("evidence", []) if int(e["level"]) == k] for k in LEVELS}}
            for t in data["tasks"]}
    return {"written_by": "tests/toporlogy/test_geometry_program.py --write", "levels": {str(k): v for k, v in LEVELS.items()}, "tasks": rows}


def levels_table(data: dict[str, Any]) -> str:
    L = [MARK[0], "", "| Task | " + " | ".join(str(k) for k in LEVELS) + " | Decision |", "|:---|" + "---:|" * len(LEVELS) + ":---|"]
    for t in data["tasks"]:
        n = Counter(int(e["level"]) for e in t.get("evidence", []))
        L.append(f"| {t['id']} {t['title']} | " + " | ".join(str(n[k]) if n[k] else "" for k in LEVELS) + f" | {t['decision'] or ''} |")
    return "\n".join([*L, "", MARK[1]])


def not_a_direction(d: dict[str, Any], read: dict[str, str]) -> list[str]:
    """What is wrong with the record of a research direction."""
    i, out = d["id"], known(d["id"], {"code": d["code"], "tests": [], "claims": []})
    out += [f"{i}: {k} says too little" for k, n in DIRECTION.items() if len(d.get(k, "")) < n]
    out += [f"{i}: no {k}" for k in ("literature", "hypotheses", "baselines", "protocol", "counterexamples", "datasets", "limitations", "records") if not d.get(k)]
    out += [f"{i}: record {r} does not exist" for r in d["records"] if not (REPO / "docs" / "foundations" / "prereg" / f"{r}.md").is_file()]
    out += [f"{i}: {p} does not exist" for p in d["datasets"] if not (REPO / p).is_file()]
    out += [f"{i}: {v['title']}: how far it was read is not said" for v in d["literature"] if v["read"] not in read or not v["where"]]
    for h in d["hypotheses"]:
        if not h["outcome"].startswith(OUTCOMES) or len(h["falsified_if"]) < 10 or len(h["evidence"]) < 30:
            out.append(f"{h['id']}: no outcome, no way to falsify it, or no evidence")
    words = json.dumps({k: d[k] for k in ("gap", "contribution", "here", "hypotheses")}).lower()
    return out + [f"{i}: says {w!r}" for w in ("novel", "first time", "breakthrough", "journal", "publishable") if w in words]


def research_page(reg: dict[str, Any]) -> str:
    L = ["# Research directions", "", "Written from `research_registry.json` by `python tests/toporlogy/test_geometry_program.py --write`.", "", reg["what"], "",
         "How far a source was read: " + "; ".join(f"*{k}*: {v}" for k, v in reg["read"].items()) + ".", "", "| | Direction | Hypotheses |", "|:---|:---|:---|"]
    L += [f"| {d['id']} | {d['title']} | " + "; ".join(f"{h['id']} {h['outcome']}" for h in d["hypotheses"]) + " |" for d in reg["directions"]]
    for d in reg["directions"]:
        L += ["", f"## {d['id']}: {d['title']}", "", f"**Open problem.** {d['open_problem']}", "", "**What others have.**", "",
              *[f"* {v['who']} ({v['year']}), *{v['title']}*, {v['where']}: {v['said']} [{v['read']}]" for v in d["literature"]], "",
              f"**What is here.** {d['here']} Records: " + ", ".join(f"[{r}](../foundations/prereg/{r}.md)" for r in d["records"]) + ".", "",
              f"**Is there a gap?** {d['gap']}", "", f"**Question.** {d['question']}", "", f"**What it could add.** {d['contribution']}", ""]
        for h in d["hypotheses"]:
            L += [f"**{h['id']}: {h['outcome']}.** {h['text']} *Falsified if* {h['falsified_if']}. *Evidence:* {h['evidence']}", ""]
        L += ["**Compared with:** " + "; ".join(d["baselines"]) + ".", "", "**Protocol:** " + "; ".join(d["protocol"]) + ".", "", "**Counterexamples.** " + " ".join(d["counterexamples"]), "",
              f"**Cost.** {d['cost']}", "", "**Data:** " + ", ".join(f"[{Path(p).name}](../../{p})" for p in d["datasets"]) + ".", "", "**Limits.** " + " ".join(d["limitations"])]
        if d["abandoned"]:
            L += ["", "**Tried and given up.** " + " ".join(d["abandoned"])]
    return "\n".join(L).rstrip("\n") + "\n"


def pages() -> dict[Path, str]:
    data = load("tasks.json")
    text = OUT["levels"].read_text(encoding="utf-8")
    head, rest = text.split(MARK[0])[0], text.split(MARK[1])[1]
    return {OUT["plan"]: plan_page(data), OUT["audit"]: audit_page(data, load("audit.json")),
            OUT["graph"]: json.dumps(graph(data), indent=1) + "\n",
            OUT["matrix"]: json.dumps(matrix(data), ensure_ascii=False, indent=1) + "\n",
            OUT["levels"]: head + levels_table(data) + rest, OUT["research"]: research_page(load("research_registry.json"))}


def test_gp0_1_every_task_has_a_criterion_and_every_name_exists() -> None:
    tasks = load("tasks.json")["tasks"]
    assert len(tasks) == len({t["id"] for t in tasks}) >= 72
    found = [p for t in tasks for p in problems(t)]
    assert not found, "\n".join(found)


def test_gp0_2_needs_exist_and_make_no_circle() -> None:
    data = load("tasks.json")
    ids = {t["id"] for t in data["tasks"]}
    assert all(set(t["needs"]) <= ids for t in data["tasks"]) and set(order(data["tasks"])) == ids
    assert {t["gate"] for t in data["tasks"]} == set(data["gates"])


def test_gp0_3_the_audit_names_what_exists() -> None:
    audit, tasks = load("audit.json"), {t["id"] for t in load("tasks.json")["tasks"]}
    found = [p for i in audit["items"] for p in known(i["id"], i)]
    found += [f"{i['id']}: class" for i in audit["items"] if i["class"] not in CLASSES]
    found += [f"{i['id']}: task {t}" for i in audit["items"] for t in i["tasks"] if t not in tasks]
    found += [f"{i['id']}: {i['class']} without code or tests" for i in audit["items"] if i["class"] == DONE and not (i["code"] and i["tests"])]
    assert not found, "\n".join(found)


def test_gp0_4_the_pages_are_those_of_the_data() -> None:
    old = [str(p.relative_to(REPO)) for p, text in pages().items() if p.read_text(encoding="utf-8") != text]
    assert not old, f"python tests/toporlogy/test_geometry_program.py --write ({', '.join(old)})"


def test_gp0_5_links_between_the_pages_lead_somewhere() -> None:
    bad = []
    for page in sorted(DOCS.rglob("*.md")):
        if page.name == "PROGRAM.md":
            continue
        for target in re.findall(r"\]\((?!https?:|#)([^)#\s]+)", page.read_text(encoding="utf-8")):
            if not (page.parent / target).exists():
                bad.append(f"{page.name}: {target}")
    assert not bad, bad


def test_gp0_7_the_directions_of_research() -> None:
    reg = load("research_registry.json")
    assert [d["id"] for d in reg["directions"]] == [f"R{i}" for i in range(1, 7)]
    found = [p for d in reg["directions"] for p in not_a_direction(d, reg["read"])]
    assert not found, "\n".join(found)
    d = reg["directions"][0]
    for change, says in (({"gap": ""}, "too little"), ({"counterexamples": []}, "no counterexamples"), ({"contribution": "a novel method for all"}, "novel"),
                         ({"hypotheses": [{**d["hypotheses"][0], "outcome": "likely"}]}, "no outcome")):
        assert any(says in p for p in not_a_direction({**d, **change}, reg["read"])), says


def test_gp0_8_every_benchmark_has_its_numbers_and_every_file_a_benchmark() -> None:
    reg = load("benchmark_registry.json")["benchmarks"]
    assert len({v["id"] for v in reg}) == len(reg) >= 26
    data = {p for v in reg for p in v["data"]}
    lost = [p for p in data if not (REPO / p).is_file()] + [v["id"] for v in reg if not (HERE / v["test"]).is_file() or v["level"] not in LEVELS or not v["reference"]]
    lost += [f"{v['id']}: {w}" for v in reg for w in v["run"].split() if w.endswith(".py") and not (REPO / w).is_file()]
    assert not lost, lost
    own = {"audit.json", "tasks.json", "dependency_graph.json", "validation_matrix.json", "research_registry.json", "benchmark_registry.json"}
    here = {p.relative_to(REPO).as_posix() for p in [*DOCS.glob("*.json"), *(DOCS / "demos").glob("*.json"), *(REPO / "docs" / "olcumler").glob("GP_*.json")] if p.name not in own}
    assert here <= data, sorted(here - data)


@pytest.mark.parametrize("change, says", [
    ({"code": ["cad/nothing.py"]}, "does not exist"), ({"now": DONE}, "without a decision"), ({"needs": [], "accept": "good"}, "no criterion"),
    ({"decision": "PASS", "now": DONE, "result": "x" * 40, "record": ["GP_G0_audit"], "evidence": [], "limits": []}, "level 2"),
    ({"decision": "PARTIAL", "now": "EXISTING_PARTIAL", "result": "x" * 40, "record": ["GP_G0_audit"], "limits": []}, "what is missing"),
    ({"decision": "PASS", "now": "EXISTING_PARTIAL", "result": "x" * 40, "record": ["GP_G0_audit"]}, "do not go together")])
def test_gp0_6_a_record_that_says_too_much_is_found(change: dict[str, Any], says: str) -> None:
    t = next(t for t in load("tasks.json")["tasks"] if t["id"] == "G5.2")
    clean = {**t, "before": "MISSING", "now": "MISSING", "decision": None, "result": "", "record": [], "code": [], "tests": [], "claims": [], "limits": [], "evidence": []}
    assert not problems(clean)
    assert any(says in p for p in problems({**clean, **change}))


if __name__ == "__main__":
    if "--write" in sys.argv:
        for path, text in pages().items():
            path.write_text(text, encoding="utf-8")
            print("wrote", path.relative_to(REPO))
    else:
        print("\n".join(p for t in load("tasks.json")["tasks"] for p in problems(t)) or "nothing wrong")
