"""The structural dynamics program (docs/structural_dynamics): every item of PROGRAM.md has a record in
``capability_matrix.json``, every record names code and tests that exist, and the page is the one that the records give.

    python tests/toporlogy/test_dynamics_program.py --write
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

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DOCS = REPO / "docs" / "structural_dynamics"
CLASSES = {3: "üretimde, bağımsız referansla doğrulandı", 2: "üretimde, kapsamı sınırlı",
           1: "yalnız nokta ya da kesit hesabı, ya da dolaylı", 0: "yok"}
TITLES = {"WP01": "Spektral mekanik ve modal analiz", "WP02": "Rezonans ve frekans alanı", "WP03": "Sönüm",
          "WP04": "Zaman alanı ve doğrusal olmayan dinamik", "WP05": "Rastgele titreşim ve şok",
          "WP06": "Rotor, aeroelastisite, bağlaşık dinamik", "WP07": "Yorulma", "WP08": "Kırılma ve çatlak büyümesi",
          "WP09": "Kusura duyarlı tasarım", "WP10": "Kompozit ve sandviç", "WP11": "Dinamik metamalzeme",
          "WP12": "Dinamik topoloji optimizasyonu", "WP13": "Genel ağda üretilebilirlik", "WP14": "Başarım",
          "WP15": "Doğrulama ve validasyon", "WP16": "Bilimsel güvence, YKN, Uncertis",
          "WP17": "Demonstrasyonlar", "EK": "Kütle, atalet, momentum ve dönme (programa ek istek)"}


def program_items() -> list[tuple[str, str]]:
    """(work package, item) for every bullet under a work package of PROGRAM.md."""
    wp, out = None, []
    for line in (DOCS / "PROGRAM.md").read_text(encoding="utf-8").split("\n"):
        if m := re.match(r"^# (WP\d+)", line):
            wp = m.group(1)
        elif re.match(r"^# (18|19|20|Nihai)", line):
            wp = None
        elif wp and line.startswith("- "):
            out.append((wp, line[2:].strip()))
    return out


def records() -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = json.loads((DOCS / "capability_matrix.json").read_text(encoding="utf-8"))
    return out


@cache
def names_in(path: Path) -> frozenset[str]:
    """Functions, classes and methods defined in a module."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return frozenset(n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef)))


def problems(recs: list[dict[str, Any]]) -> list[str]:
    bad = []
    for r in recs:
        who = f"{r['wp']} {r['item']}"
        if r["before"] not in CLASSES or r["now"] not in CLASSES:
            bad.append(f"{who}: class {r['before']}, {r['now']}")
        if r["now"] >= 1 and not (r["code"] and r["tests"]):
            bad.append(f"{who}: class {r['now']} without code or test")
        for c in r["code"]:
            mod, _, name = c.partition(":")
            path = REPO / "src" / "toporlogy" / mod
            if not path.is_file():
                path = REPO / mod
            if not path.is_file():
                bad.append(f"{who}: {mod} does not exist")
            elif name and name not in names_in(path):
                bad.append(f"{who}: {c} does not exist")
        bad += [f"{who}: test {t} does not exist" for t in r["tests"] if not (HERE / t).is_file()]
        if r["now"] != r["before"] and not r["slice"]:
            bad.append(f"{who}: class changed without the slice that changed it")
    return bad


def page(recs: list[dict[str, Any]]) -> str:
    wps = [w for w in TITLES if any(r["wp"] == w for r in recs)]
    out = ["# Yetenek matrisi (üretilmiş dosya)", "",
           "Kaynak `capability_matrix.json`; yeniden üretim `python tests/toporlogy/test_dynamics_program.py --write`. "
           "Her satır [PROGRAM.md](PROGRAM.md) içindeki bir maddedir (EK satırları programa ek istektir). *Önce*: denetlenen "
           "commit `e88f961`; *şimdi*: bu dal. Adı geçen kod ve test dosyalarının varlığını bir test denetler.", "",
           "| Sınıf | Anlamı |", "|:---:|:---|", *[f"| {k} | {v} |" for k, v in CLASSES.items()], "",
           "Sınıf 3 deneysel doğrulama anlamına gelmez: referans kapalı biçim, ikinci bir kod ya da yayımlanmış sayıdır.", "",
           "| Paket | Konu | Madde | Önce 3 / 2 / 1 / 0 | Şimdi 3 / 2 / 1 / 0 |", "|:---|:---|---:|:---:|:---:|"]

    def split(key: str, w: str) -> str:
        n = Counter(r[key] for r in recs if r["wp"] == w)
        return " / ".join(str(n[k]) for k in (3, 2, 1, 0))
    out += [f"| [{w}](#{w.lower()}) | {TITLES[w]} | {sum(r['wp'] == w for r in recs)} | {split('before', w)} | "
            f"{split('now', w)} |" for w in wps]
    for w in wps:
        out += ["", f"## {w}", "", f"{TITLES[w]}.", "", "| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |",
                "|:---|:---:|:---:|:---|:---|:---|:---|"]
        for r in recs:
            if r["wp"] == w:
                code = "<br>".join(f"`{c}`" for c in r["code"]) or "—"
                tests = "<br>".join(f"`{t}`" for t in r["tests"]) or "—"
                out.append(f"| {r['item'].replace('|', chr(92) + '|')} | {r['before']} | {r['now']} | {code} | {tests} | "
                           f"{r['slice'] or '—'} | {r['note'] or '—'} |")
    return "\n".join(out) + "\n"


def test_every_item_of_the_program_has_a_record() -> None:
    want = Counter(program_items())
    got = Counter((r["wp"], r["item"]) for r in records() if r["wp"] != "EK")
    assert sum(want.values()) == 576
    assert got == want


def test_records_name_code_and_tests_that_exist() -> None:
    assert not problems(records())


def test_a_wrong_record_is_seen() -> None:
    r = dict(records()[0], now=3, before=0, code=["solvers/eigen.py:no_such_function"], tests=["test_no.py"], slice="")
    assert len(problems([r])) == 3
    assert len(problems([dict(r, code=[], tests=[], slice="DY1")])) == 1


def test_the_page_is_up_to_date() -> None:
    assert (DOCS / "CURRENT_CAPABILITY_MATRIX.md").read_text(encoding="utf-8") == page(records())


if __name__ == "__main__":
    if "--write" not in sys.argv:
        sys.exit(f"usage: python {Path(__file__).name} --write")
    for line in problems(records()):
        print(line)
    (DOCS / "CURRENT_CAPABILITY_MATRIX.md").write_text(page(records()), encoding="utf-8", newline="\n")
