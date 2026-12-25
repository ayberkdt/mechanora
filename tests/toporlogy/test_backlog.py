"""The development backlog: a state for each of the 93 research tasks, with evidence for what is called done.

``docs/advanced_mechanics_materials_research/backlog.json`` holds states, results and evidence; titles, dependencies and
acceptance criteria stay in ``schemas/research_tasks.json``. ``BACKLOG.md`` is generated from both::

    python tests/toporlogy/test_backlog.py --write
    python tests/toporlogy/test_backlog.py --ready        # tasks whose dependencies are finished, best score first
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[2]
FOLDER = REPO / "docs" / "advanced_mechanics_materials_research"
OUT = FOLDER / "BACKLOG.md"
LABEL = {"done": "bitti", "partly": "kısmen", "open": "açık", "dropped": "bırakıldı"}


def backlog() -> dict[str, Any]:
    data: dict[str, Any] = json.loads((FOLDER / "backlog.json").read_text(encoding="utf-8"))
    return data


def research() -> dict[str, dict[str, Any]]:
    return {t["id"]: t for t in json.loads((FOLDER / "schemas" / "research_tasks.json").read_text(encoding="utf-8"))["tasks"]}


def ready(data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> list[str]:
    """Open or partly finished tasks whose dependencies are all finished (partly counts), by the score of the research."""
    state = {r["id"]: r["state"] for r in data["tasks"]}
    free = [i for i, s in state.items() if s in ("open", "partly")
            and all(state[d] in ("done", "partly") for d in tasks[i]["depends_on"])]
    return sorted(free, key=lambda i: tasks[i]["rank"])


def render(data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> str:
    rows = data["tasks"]
    count = {s: sum(r["state"] == s for r in rows) for s in data["states"]}
    L = ["# Geliştirme listesi (üretilmiş dosya; kaynak `backlog.json` ve `schemas/research_tasks.json`)", "",
         f"93 işin {count['done']}'i bitti, {count['partly']}'si kısmen bitti, {count['open']}'i açık ({data['date']}). \"Bitti\", bütün "
         "kabul ölçütlerinin ölçülmüş bir sonuçla karşılandığı anlamına gelir; dayanağı aşağıda ve ilgili ön kayıtta. Yeniden üretim: "
         "`python tests/toporlogy/test_backlog.py --write`; sıradakiler: `--ready`.", "",
         "| Aşama | Bitti | Kısmen | Açık |", "|:---|---:|---:|---:|"]
    for k, title in data["phases"].items():
        c = [sum(r["state"] == s for r in rows if str(r["phase"]) == k) for s in ("done", "partly", "open")]
        L.append(f"| {k} {title} | {c[0]} | {c[1]} | {c[2]} |")
    L += ["", "## Sıradaki işler", "", "Bağımlılıkları karşılanmış, puan sırasıyla ilk on beş:", "",
          "| İş | Başlık | Aşama | Sprint | Puan | Açtığı işler |", "|:---|:---|---:|:---|---:|---:|"]
    at = {r["id"]: r for r in rows}
    for i in ready(data, tasks)[:15]:
        t = tasks[i]
        L.append(f"| {i} | {t['title']} | {at[i]['phase']} | {at[i]['sprint']} | {t['score']:.2f} | {len(t['unlocks'])} |")
    L += ["", "## Biten ve kısmen biten işler", ""]
    for r in rows:
        if r["state"] in ("done", "partly"):
            L += [f"### {r['id']} {tasks[r['id']]['title']} — {LABEL[r['state']]}", "",
                  "Dilim: " + ", ".join(f"[{s}](../foundations/prereg/{Path(data['slices'][s]).name})" for s in r["slices"]), "",
                  "| Kabul ölçütü | Sonuç |", "|:---|:---|"]
            L += [f"| {a} | {b} |" for a, b in zip(tasks[r["id"]]["acceptance"], r["results"], strict=True)]
            L += ["", "Kanıt: " + ", ".join(f"`{e}`" for e in r["evidence"]) + "."]
            L += ["Kalan: " + r["left"] + "."] if r.get("left") else []
            L.append("")
    L += ["## Uygulama sırasında çıkan yeni işler", "", "| Kimlik | İş | Nereden | Hangi işe yarar | Durum |",
          "|:---|:---|:---|:---|:---|"]
    L += [f"| {n['id']} | {n['title']} | {n['from']} | {', '.join(n['serves'])} | {LABEL[n['state']]} |" for n in data["added"]]
    L += ["", "## Bütün işler", "", "| İş | Başlık | Aşama | Sprint | Durum | Bekledikleri |", "|:---|:---|---:|:---|:---|:---|"]
    for r in rows:
        waits = [d for d in tasks[r["id"]]["depends_on"] if at[d]["state"] == "open"]
        L.append(f"| {r['id']} | {tasks[r['id']]['title']} | {r['phase']} | {r['sprint']} | {LABEL[r['state']]} | "
                 f"{', '.join(waits) if r['state'] == 'open' and waits else '—'} |")
    return "\n".join(L) + "\n"


def test_bl1_every_research_task_has_one_state() -> None:
    data, tasks = backlog(), research()
    assert [r["id"] for r in data["tasks"]] == list(tasks) and len(tasks) == 93
    for r in data["tasks"]:
        assert r["state"] in data["states"] and str(r["phase"]) in data["phases"] and r["sprint"] in data["sprints"], r["id"]


def problems(r: dict[str, Any], data: dict[str, Any], tasks: dict[str, dict[str, Any]]) -> list[str]:
    """What is missing for the state that a row claims."""
    out, state = [], {x["id"]: x["state"] for x in data["tasks"]}
    if r["state"] in ("done", "partly"):
        results = r.get("results", [])
        if len(results) != len(tasks[r["id"]]["acceptance"]):
            out.append("one result per acceptance criterion")
        if any(not x.startswith(("met", "missed", "open")) or (x.startswith("met") and len(x) < 12) for x in results):
            out.append("a result says met, missed or open, and what was found")
        if r["state"] == "done" and any(not x.startswith("met") for x in results):
            out.append("done with a criterion that is not met")
        if r["state"] == "partly" and not (r.get("left") or any(not x.startswith("met") for x in results)):
            out.append("partly without anything left")
        out += [f"evidence {e} does not exist" for e in r.get("evidence", []) if not (REPO / e).is_file()]
        if not r.get("evidence") or not r.get("slices"):
            out.append("no evidence or no record")
        out += [f"slice {s} has no record" for s in r.get("slices", []) if not (REPO / data["slices"].get(s, "none")).is_file()]
        out += [f"rests on {d}, which is open" for d in tasks[r["id"]]["depends_on"] if state[d] not in ("done", "partly")]
    elif r["state"] == "dropped" and not r.get("left"):
        out.append("dropped without a reason")
    elif r["state"] == "open" and (r.get("results") or r.get("slices")):
        out.append("open with results")
    return out


def test_bl2_what_is_called_done_has_results_and_evidence() -> None:
    data, tasks = backlog(), research()
    assert not {r["id"]: p for r in data["tasks"] if (p := problems(r, data, tasks))}


@pytest.mark.parametrize(("change", "message"), [
    ({"results": ["met: 1e-3 of 1e-2", "missed: 0.4 instead of 0.3", "met: yes, in all cases"]}, "not met"),
    ({"results": ["met: 1e-3 of 1e-2"]}, "one result per"), ({"results": ["met", "met", "met"]}, "what was found"),
    ({"evidence": ["src/toporlogy/core/nothing.py"]}, "does not exist"), ({"evidence": []}, "no evidence"),
    ({"slices": ["SX9"]}, "no record"), ({"state": "open"}, "open with results")])
def test_bl3_an_unfounded_state_is_seen(change: dict[str, Any], message: str) -> None:
    data, tasks = backlog(), research()
    row = next(r for r in data["tasks"] if r["id"] == "WP01-T2")
    assert any(message in p for p in problems(row | change, data, tasks))


def test_bl4_order_of_work() -> None:
    data, tasks = backlog(), research()
    first = ready(data, tasks)
    state = {r["id"]: r["state"] for r in data["tasks"]}
    assert first and all(state[i] != "done" for i in first)
    assert {d for n in data["added"] for d in n["serves"]} <= set(tasks)


def test_bl5_the_page_is_current() -> None:
    assert OUT.read_text(encoding="utf-8") == render(backlog(), research()), \
        "BACKLOG.md is stale: python tests/toporlogy/test_backlog.py --write"


if __name__ == "__main__":
    if "--write" in sys.argv:
        OUT.write_text(render(backlog(), research()), encoding="utf-8", newline="\n")
        print(f"wrote {OUT}")
    if "--ready" in sys.argv:
        for name in ready(backlog(), research()):
            print(name, research()[name]["title"])
