"""The foundation plan (docs/foundation_plan): every one of its 84 tasks has a record in ``audit.json``, every record names
code, tests and claims that exist, a class has the evidence it needs, and the state of a gate is worked out from its tasks
(prereg FD_V01_audit.md, V01-1 to V01-7).

    python tests/toporlogy/test_foundation_plan.py --write       # AUDIT.md, DEPENDENCY_GRAPH.md
    python tests/toporlogy/test_foundation_plan.py --ready       # tasks whose dependencies are finished, in the order of the plan
"""
from __future__ import annotations

import ast
import json
import sys
from collections import Counter
from functools import cache
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DOCS = REPO / "docs" / "foundation_plan"
OUT, GRAPH = DOCS / "AUDIT.md", DOCS / "DEPENDENCY_GRAPH.md"
CLASSES = {"MISSING": "yok", "PARTIAL": "bir bölümü var", "EXISTING_NOT_VERIFIED": "var, bağımsız kanıtı yok",
           "EXISTING_VERIFIED": "var ve bağımsız kanıtı var", "NOT_APPLICABLE": "bu depoya uygun değil"}
DONE = "EXISTING_VERIFIED"
DECISIONS = ("PASS", "PARTIAL", "FAIL", "BLOCKED")
RECORDS = ("V01", "V02", "V07")                      # tasks about records: there is no number to compare with another code


def plan() -> dict[str, dict[str, Any]]:
    data = json.loads((DOCS / "plan" / "06_BACKLOG" / "tasks.json").read_text(encoding="utf-8"))
    return {t["id"]: t for t in data["tasks"]}


def packages() -> dict[str, dict[str, Any]]:
    data = json.loads((DOCS / "plan" / "06_BACKLOG" / "tasks.json").read_text(encoding="utf-8"))
    return {p["id"]: p for p in data["packages"]}


def audit() -> dict[str, Any]:
    data: dict[str, Any] = json.loads((DOCS / "audit.json").read_text(encoding="utf-8"))
    return data


@cache
def names_in(path: Path) -> frozenset[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return frozenset(n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef)))


@cache
def independent_tests() -> frozenset[str]:
    """Test files classified as analytical or as a comparison with an independent implementation."""
    from _vv_layers import FILE_LAYERS  # type: ignore[import-not-found]
    return frozenset(k for k, v in FILE_LAYERS.items() if {"AN", "IS"} & set(v))


@cache
def claim_kinds() -> dict[str, frozenset[str]]:
    from toporlogy.configuration.claims import CLAIMS
    return {c.id: frozenset(e.kind for e in c.evidence) for c in CLAIMS}


def problems(name: str, r: dict[str, Any], data: dict[str, Any]) -> list[str]:
    """What is missing for the class that a record claims."""
    from toporlogy.configuration.claims import INDEPENDENT
    out = []
    for key in ("before", "now"):
        if r[key] not in CLASSES:
            out.append(f"{name}: unknown class {r[key]!r}")
    for c in r["code"]:
        mod, _, what = c.partition(":")
        path = REPO / "src" / "toporlogy" / mod
        if not path.is_file():
            out.append(f"{name}: {mod} does not exist")
        elif what and what not in names_in(path):
            out.append(f"{name}: {c} does not exist")
    out += [f"{name}: test {t} does not exist" for t in r["tests"] if not (HERE / t).is_file()]
    out += [f"{name}: claim {c} does not exist" for c in r["claims"] if c not in claim_kinds()]
    now = r["now"]
    if not r["has"]:
        out.append(f"{name}: nothing is said about what there is")
    if now == "MISSING" and r["code"]:
        out.append(f"{name}: missing, but it names code")
    if now in ("PARTIAL", "EXISTING_NOT_VERIFIED", DONE) and not (r["code"] and r["tests"]):
        out.append(f"{name}: {now} without code or tests")
    if now in ("MISSING", "PARTIAL") and not r["missing"]:
        out.append(f"{name}: {now} without a word about what is missing")
    if now == DONE and name not in RECORDS:
        good = any(claim_kinds().get(c, frozenset()) & set(INDEPENDENT) for c in r["claims"])
        if not good and not independent_tests() & set(r["tests"]):
            out.append(f"{name}: called verified without independent evidence")
    if now != r["before"] or r.get("slice"):
        for s in r.get("slice", "").split():
            if not (REPO / "docs" / "foundations" / "prereg" / f"{s}.md").is_file():
                out.append(f"{name}: slice {s} has no record")
        if not r.get("slice"):
            out.append(f"{name}: the class changed without a slice")
        if r.get("decision") not in DECISIONS or len(r.get("result", "")) < 20:
            out.append(f"{name}: a finished slice needs a decision and what was found")
        if r.get("decision") == "PASS" and now != DONE:
            out.append(f"{name}: PASS, but the class is {now}")
        if r.get("decision") != "PASS" and now == DONE and r["before"] != DONE:
            out.append(f"{name}: verified without PASS")
    return out


def gates(data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> dict[str, tuple[int, int, bool]]:
    """(finished, all, open) of every gate: open when no task up to it is left."""
    out, clear = {}, True
    for g in sorted({t["gate"] for t in tasks.values()}):
        own = [i for i, t in tasks.items() if t["gate"] == g]
        done = sum(data["tasks"][i]["now"] in (DONE, "NOT_APPLICABLE") for i in own)
        clear = clear and done == len(own)
        out[g] = (done, len(own), clear)
    return out


def ready(data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> list[str]:
    done = {i for i, r in data["tasks"].items() if r["now"] in (DONE, "NOT_APPLICABLE")}
    return [i for i, t in tasks.items() if i not in done and set(t["depends_on"]) <= done]


def render(data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> str:
    rows, base = data["tasks"], data["baseline"]
    now, before = Counter(r["now"] for r in rows.values()), Counter(r["before"] for r in rows.values())
    L = ["# Denetim: planın 84 işi ve deponun durumu (üretilmiş dosya)", "",
         "Kaynak `audit.json` ve `plan/06_BACKLOG/tasks.json`; yeniden üretim `python tests/toporlogy/test_foundation_plan.py --write`. "
         "Adı geçen her dosyanın, fonksiyonun, testin ve iddianın var olduğunu bir test denetler; kapıların durumu işlerden "
         "hesaplanır, elle yazılmaz.", "",
         f"*Önce*: denetlenen commit `{base['commit'][:7]}` ({base['date']}); *şimdi*: bu dal.", "",
         "| Sınıf | Anlamı | Önce | Şimdi |", "|:---|:---|---:|---:|",
         *[f"| {k} | {v} | {before[k]} | {now[k]} |" for k, v in CLASSES.items()], "",
         "EXISTING_VERIFIED kapalı biçim, üretilmiş çözüm, yayımlanmış sayı ya da başka bir kodla karşılaştırma demektir; "
         "ölçümle doğrulama demek değildir.", "", "## Kapılar", "", "| Kapı | Hedef | Biten iş | Durum |", "|:---|:---|---:|:---|"]
    for g, (done, n, clear) in gates(data, tasks).items():
        L.append(f"| {g} | {data['gates'][g]} | {done} / {n} | {'açık' if clear else 'kapalı'} |")
    first = ready(data, tasks)
    L += ["", "Önkoşulları bitmiş işler, planın sırasıyla: " + (", ".join(first) or "yok") + ".", "",
          "## Denetimde koşulan iddialar", "", data["sampled"]["what"], "", "| İddia | Paket | Test | Sonuç |", "|:---|:---|---:|:---|",
          *[f"| `{c['claim']}` | {c['package']} | {c['tests']} | {c['result']} |" for c in data["sampled"]["claims"]], "",
          "## Ortam", "", "| | |", "|:---|:---|", *[f"| {k} | {v} |" for k, v in base["environment"].items()]]
    pk = packages()
    for p, info in pk.items():
        own = [i for i, t in tasks.items() if t["package"] == p]
        c = Counter(rows[i]["now"] for i in own)
        L += ["", f"## {p} — {info['name']}", "",
              ", ".join(f"{c[k]} {k}" for k in CLASSES if c[k]) + ".", ""]
        for i in own:
            r, t = rows[i], tasks[i]
            cls = r["now"] if r["now"] == r["before"] else f"{r['before']} → {r['now']}"
            L += [f"### {i} — {t['title']}", "", f"{t['gate']} · **{cls}** · önkoşul: {', '.join(t['depends_on']) or 'yok'}", "",
                  f"- **Var:** {r['has']}."]
            if r["missing"]:
                L.append(f"- **Eksik:** {r['missing']}.")
            if r.get("result"):
                L.append(f"- **Bu programda:** {r['result']} Karar: {r['decision']}.")
            if r.get("slice"):
                L.append("- Dilim: " + ", ".join(f"[{s}](../foundations/prereg/{s}.md)" for s in r["slice"].split()))
            if r["code"]:
                L.append("- Kod: " + ", ".join(f"`{x}`" for x in r["code"]))
            if r["tests"]:
                L.append("- Test: " + ", ".join(f"`{x}`" for x in r["tests"]))
            if r["claims"]:
                L.append("- İddia: " + ", ".join(f"`{x}`" for x in r["claims"]))
            if r["earlier"]:
                L.append("- Eski dilimler: " + ", ".join(r["earlier"]))
            L.append("")
    return "\n".join(L).rstrip("\n") + "\n"


def render_graph(data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> str:
    style = {DONE: "done", "PARTIAL": "partly", "MISSING": "none", "EXISTING_NOT_VERIFIED": "partly", "NOT_APPLICABLE": "done"}
    L = ["# Bağımlılıklar ve ilk dilimler (üretilmiş dosya)", "",
         "Kaynak `audit.json` ve `plan/06_BACKLOG/tasks.json`; yeniden üretim `python tests/toporlogy/test_foundation_plan.py --write`. "
         "Ok, önce bitmesi gereken işten çıkar. Koyu: bitti; açık: bir bölümü var; boş: yok.", "", "## Kapı kapı işler", ""]
    for some in (("G0", "G1"), ("G2",), ("G3",), ("G4",), ("G5", "G6")):
        own = [i for i, t in tasks.items() if t["gate"] in some]
        L += [f"### {' ve '.join(some)}", "", "```mermaid", "flowchart LR"]
        shown = set(own)
        for i in own:
            for d in tasks[i]["depends_on"]:
                L.append(f"  {d} --> {i}")
                shown.add(d)
        for i in sorted(shown, key=list(tasks).index):
            L.append(f"  {i}[\"{i} {tasks[i]['title'].replace(chr(34), '')}\"]:::{style[data['tasks'][i]['now']]}")
        L += ["  classDef done fill:#1f6f4a,color:#ffffff,stroke:#1f6f4a", "  classDef partly fill:#d9e8df,color:#1a1a1a,stroke:#1f6f4a",
              "  classDef none fill:#ffffff,color:#1a1a1a,stroke:#8a8a8a,stroke-dasharray:4 3", "```", ""]
    L += ["## İlk üç dilim", ""]
    for k, f in enumerate(data["first"], 1):
        L += [f"{k}. **{f['task']} — {tasks[f['task']]['title']}.** {f['problem']}.",
              f"   - İş: {f['work']}.", f"   - Kabul: {f['accept']}."]
    L += ["", "Sonra planın sırasıyla C02, M01, S01, S02, T01, V03, V04 ve G1 değerlendirmesi; doğrusal olmayan işler (S04, T02) "
          "G1 değerlendirmesinden önce başlamaz."]
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------------------------------------- the checks
def test_v01_1_every_task_has_one_record() -> None:
    tasks, data = plan(), audit()
    assert len(tasks) == 84 and list(data["tasks"]) == list(tasks)
    order = {i: k for k, i in enumerate(tasks)}
    for i, t in tasks.items():
        assert all(order[d] < order[i] and tasks[d]["gate"] <= t["gate"] for d in t["depends_on"]), i


def test_v01_2_and_3_records_have_what_their_class_needs() -> None:
    data = audit()
    assert not [p for i, r in data["tasks"].items() for p in problems(i, r, data)]


@pytest.mark.parametrize(("change", "message"), [
    ({"code": ["fem/mesh/nothing.py"]}, "does not exist"), ({"code": ["fem/mesh/problem.py:Nothing"]}, "does not exist"),
    ({"claims": [], "tests": ["test_cli.py"]}, "without independent evidence"), ({"tests": []}, "without code or tests"),
    ({"now": "PARTIAL", "missing": ""}, "what is missing"),
    ({"before": "PARTIAL", "slice": "", "decision": "PASS", "result": "x" * 30}, "without a slice")])
def test_v01_4_a_wrong_record_is_seen(change: dict[str, Any], message: str) -> None:
    data = audit()
    row = {**data["tasks"]["C02"], "before": DONE, "now": DONE, "slice": ""}
    assert any(message in p for p in problems("C02", row | change, data))


def test_v01_5_gates_are_worked_out() -> None:
    data, tasks = audit(), plan()
    g = gates(data, tasks)
    assert [n for _, n, _ in g.values()] == [3, 8, 24, 21, 15, 11, 2] and set(g) == set(data["gates"])
    some = json.loads(json.dumps(data))
    for i, t in tasks.items():
        if t["gate"] <= "G1":
            some["tasks"][i]["now"] = DONE
    some["tasks"]["T06"]["now"] = "PARTIAL"
    assert gates(some, tasks)["G1"][2] and not gates(some, tasks)["G2"][2]
    some["tasks"]["V02"]["now"] = "PARTIAL"
    assert not gates(some, tasks)["G0"][2] and not gates(some, tasks)["G1"][2]              # no gate opens over a gap


def test_v01_6_ten_claims_of_the_audited_commit() -> None:
    data = audit()
    got = data["sampled"]["claims"]
    assert len(got) == 10 and len({c["package"] for c in got}) >= 7
    assert all(c["claim"] in claim_kinds() and c["tests"] > 0 for c in got)


def test_v01_7_the_pages_are_current() -> None:
    for path, text in ((OUT, render(audit(), plan())), (GRAPH, render_graph(audit(), plan()))):
        assert path.read_text(encoding="utf-8") == text, \
            f"{path.name} is stale: python tests/toporlogy/test_foundation_plan.py --write"


if __name__ == "__main__":
    sys.path[:0] = [str(HERE), str(REPO / "src")]
    if "--write" in sys.argv:
        for line in [p for i, r in audit()["tasks"].items() for p in problems(i, r, audit())]:
            print(line)
        OUT.write_text(render(audit(), plan()), encoding="utf-8", newline="\n")
        GRAPH.write_text(render_graph(audit(), plan()), encoding="utf-8", newline="\n")
        print(f"wrote {OUT.name}, {GRAPH.name}")
    if "--ready" in sys.argv:
        for name in ready(audit(), plan()):
            print(name, plan()[name]["gate"], plan()[name]["title"])
