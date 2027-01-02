"""The strict-xfail and skip ledger ``docs/vv_kutugu.json`` matches the test suite (08 §2: register, catch XPASS).

* every xfail marker in the suite is strict, so an unexpected pass (XPASS) fails the run;
* an xfail fails by its assertion, or by the exception that its marker names: a test that breaks for another reason is no
  registered miss (``_verification.missed_by_comparison``);
* the ledger lists exactly the collected strict xfails (slow ones included), each with reason, model/backend, risk,
  resolution condition and an existing record;
* the ledger lists exactly the skip sites in the test sources (``pytest.skip``, ``importorskip``, ``skipif``);
* a record leaves the ledger only for ``docs/vv_kapanan.json``, with what had been registered and measured, why it was closed
  and the tests that hold now: ``fixed`` keeps its test and its limit, ``corrected`` and ``finding`` name others instead;
* ``docs/vv_kutugu.md`` and ``docs/vv_kapanan.md`` are the renderings of the two JSON files, and the record of every closed miss
  ends with a table that says what became of it.

The xfail list comes from the conftest hook (``_verification.COLLECTED``, filled before ``-m`` deselection); when this
session did not collect every test file (e.g. only this file was selected), a ``--collect-only`` subprocess fills it.

    python tests/toporlogy/test_catalog_ledger.py --write       # re-render the two pages after editing the JSON files
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import pytest

import _verification as V

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LEDGER = REPO / "docs" / "vv_kutugu.json"
RENDERED = REPO / "docs" / "vv_kutugu.md"
CLOSED = REPO / "docs" / "vv_kapanan.json"
CLOSED_PAGE = REPO / "docs" / "vv_kapanan.md"
FIELDS = ("nodeid", "kind", "model_backend", "reason", "risk", "resolution", "record", "slow")
CLOSED_FIELDS = ("nodeid", "as", "registered", "why", "now", "record", "risk", "date")
SKIP_SITE = re.compile(r"pytest\.skip\(|importorskip\(|mark\.skipif\(|mark\.skip\(|pytest\.xfail\(")
SELF = {"conftest.py", "_verification.py", Path(__file__).name}


def ledger() -> dict[str, Any]:
    return json.loads(LEDGER.read_text(encoding="utf-8"))


def register() -> dict[str, Any]:
    return json.loads(CLOSED.read_text(encoding="utf-8"))


def _test_files() -> set[str]:
    return {p.relative_to(REPO).as_posix() for p in HERE.glob("test_*.py")}


def collected() -> list[dict[str, Any]]:
    """Collected items of the whole suite with their markers (this session's, or a collect-only subprocess)."""
    have = {r["nodeid"].split("::")[0] for r in V.COLLECTED}
    if _test_files() <= have:
        return list(V.COLLECTED)
    with tempfile.TemporaryDirectory() as d:
        dump = Path(d) / "collected.json"
        env = dict(os.environ, TOPORLOGY_COLLECT_DUMP=str(dump))
        env["PYTHONPATH"] = os.pathsep.join(p for p in (str(REPO / "src"), env.get("PYTHONPATH", "")) if p)
        p = subprocess.run([sys.executable, "-m", "pytest", str(HERE), "--collect-only", "-q", "-p", "no:randomly",
                            "-p", "no:cacheprovider"], cwd=REPO, env=env, capture_output=True, text=True, timeout=600)
        assert dump.is_file() and p.returncode == 0, f"collection failed (exit {p.returncode}):\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}"
        return list(json.loads(dump.read_text(encoding="utf-8")))


@pytest.fixture(scope="module")
def items() -> list[dict[str, Any]]:
    return collected()


def test_every_xfail_is_strict(items: list[dict[str, Any]]) -> None:
    loose = [r["nodeid"] for r in items if any(not x["strict"] for x in r["xfail"])]
    assert not loose, f"non-strict xfail hides an XPASS; make it strict=True and add it to the ledger: {loose}"


def test_a_registered_miss_is_no_crash(tmp_path: Path) -> None:
    """Found at gate G6: F4-1 (i) of test_fem_rates_investigation.py ended in an AttributeError since the points of a rule had become a
    method of the problem, and went on counting as its registered miss."""
    (tmp_path / "conftest.py").write_text(f"import sys\nsys.path.insert(0, {str(HERE)!r})\nimport _verification as V\n\n\n"
                                          "def pytest_collection_modifyitems(items):\n    V.missed_by_comparison(items)\n")
    (tmp_path / "test_x.py").write_text("""
import pytest


@pytest.mark.xfail(strict=True, reason="0.2 beside 0.1")
def test_missed():
    assert 0.2 <= 0.1


@pytest.mark.xfail(strict=True, reason="0.2 beside 0.1")
def test_broken():
    {}["a"]


@pytest.mark.parametrize("k", [pytest.param("a", marks=pytest.mark.xfail(strict=True, raises=KeyError, reason="no a"))])
def test_named(k):
    {}[k]
""")
    p = subprocess.run([sys.executable, "-m", "pytest", "test_x.py", "-q", "-p", "no:cacheprovider"], cwd=tmp_path,
                       capture_output=True, text=True, timeout=300)
    assert "1 failed, 2 xfailed" in p.stdout and "FAILED test_x.py::test_broken" in p.stdout, p.stdout[-2000:]


def test_ledger_lists_exactly_the_collected_strict_xfails(items: list[dict[str, Any]]) -> None:
    found = {r["nodeid"] for r in items if r["xfail"]}
    listed = [e["nodeid"] for e in ledger()["xfail"]]
    assert len(listed) == len(set(listed)), "duplicate ledger entries"
    assert not found - set(listed), f"xfail tests missing from docs/vv_kutugu.json: {sorted(found - set(listed))}"
    assert not set(listed) - found, f"ledger entries that are no xfail test (fixed or renamed? remove or rename the " \
                                    f"entry): {sorted(set(listed) - found)}"


def test_ledger_entries_are_complete(items: list[dict[str, Any]]) -> None:
    data = ledger()
    slow = {r["nodeid"]: r["slow"] for r in items}
    for e in data["xfail"]:
        missing = [f for f in FIELDS if f not in e or (e[f] == "" and f != "slow")]
        assert not missing, f"{e.get('nodeid')}: missing {missing}"
        assert e["risk"] in data["risk_levels"], f"{e['nodeid']}: risk {e['risk']!r}"
        assert (REPO / e["record"]).is_file(), f"{e['nodeid']}: record {e['record']} does not exist"
        if e["nodeid"] in slow:
            assert e["slow"] == slow[e["nodeid"]], f"{e['nodeid']}: slow flag is {e['slow']}, the test's is " \
                                                   f"{slow[e['nodeid']]}"


def test_closed_records_name_the_tests_that_hold_now(items: list[dict[str, Any]]) -> None:
    data = register()
    suite = {r["nodeid"]: bool(r["xfail"]) for r in items}
    still = {e["nodeid"] for e in ledger()["xfail"]}
    ids = [e["nodeid"] for e in data["closed"]]
    assert len(ids) == len(set(ids)), "duplicate closed records"
    for e in data["closed"]:
        missing = [f for f in CLOSED_FIELDS if not e.get(f)]
        assert not missing, f"{e.get('nodeid')}: missing {missing}"
        assert e["as"] in data["kinds"], f"{e['nodeid']}: closed as {e['as']!r}"
        assert (REPO / e["record"]).is_file(), f"{e['nodeid']}: record {e['record']} does not exist"
        assert e["nodeid"] not in still, f"{e['nodeid']} is open and closed"
        gone = [n for n in e["now"] if suite.get(n, True)]
        assert not gone, f"{e['nodeid']}: these tests do not exist or are xfails: {gone}"
        if e["as"] == "fixed":
            assert e["nodeid"] in e["now"], f"{e['nodeid']} was repaired: its own test has to stay, with its limit"
        else:
            assert e["nodeid"] not in suite, f"{e['nodeid']}: another criterion needs another name"


def skip_sites() -> set[tuple[str, str]]:
    out = set()
    for p in sorted(HERE.glob("*.py")):
        if p.name in SELF:
            continue
        for line in p.read_text(encoding="utf-8").splitlines():
            if SKIP_SITE.search(line):
                out.add((p.relative_to(REPO).as_posix(), line.strip()))
    return out


def test_ledger_lists_exactly_the_skip_sites() -> None:
    listed = {(s["file"], s["site"]) for s in ledger()["skips"]}
    found = skip_sites()
    assert not found - listed, f"skip sites missing from docs/vv_kutugu.json: {sorted(found - listed)}"
    assert not listed - found, f"ledger skip entries without that source line: {sorted(listed - found)}"


def render(data: dict[str, Any]) -> str:
    n_slow = sum(e["slow"] for e in data["xfail"])
    L = ["# Strict xfail ve atlama kütüğü (üretilmiş dosya; kaynak `docs/vv_kutugu.json`)", "",
         "`tests/toporlogy/test_catalog_ledger.py` bu kütüğü toplanan testlerle karşılaştırır: her xfail strict "
         "(XPASS koşuyu kırar), kütük toplanan strict xfail listesiyle ve test kaynaklarındaki atlama noktalarıyla "
         "birebir aynı. Beklenen başarısızlık PASS sayılmaz; atlanan bir arka ucun testi NOT VERIFIED'dır. Bir xfail "
         "ancak karşılaştırmasında ya da işaretinde adı yazılı istisnayla kalabilir: başka nedenle bozulan test "
         "kayıtlı bir kaçan sınır değil, kalmış bir testtir. "
         "Yeniden üretim: `python tests/toporlogy/test_catalog_ledger.py --write`.", "",
         f"Toplam {len(data['xfail'])} strict xfail ({n_slow} tanesi yavaş pakette), {len(data['skips'])} atlama "
         "noktası.", "", "Risk düzeyleri: " + "; ".join(f"**{k}** {v}" for k, v in data["risk_levels"].items()) + ".",
         "", "## 1. Strict xfail", "", "| Test | Tür | Model / arka uç | Neden | Risk | Çözüm koşulu | Kayıt | Yavaş |",
         "|:---|:---|:---|:---|:---|:---|:---|:---|"]
    for e in data["xfail"]:
        L.append(f"| `{e['nodeid'].removeprefix('tests/toporlogy/')}` | {e['kind']} | {e['model_backend']} | "
                 f"{e['reason']} | {e['risk']} | {e['resolution']} | {e['record']} | {'evet' if e['slow'] else '—'} |")
    L += ["", "## 2. Atlama noktaları", "", "| Dosya | Nokta | Arka uç | Neyi kapsar | Atlanınca |",
          "|:---|:---|:---|:---|:---|"]
    for s in data["skips"]:
        site = s["site"].replace("|", "\\|")
        L.append(f"| {s['file'].removeprefix('tests/toporlogy/')} | `{site}` | {s['backend']} | {s['covers']} | "
                 f"{s['status_when_skipped']} |")
    return "\n".join(L) + "\n"


def _short(nodeids: list[str]) -> str:
    """Names of tests for a table, the cases of one test in one entry."""
    cases: dict[str, list[str]] = {}
    for n in nodeids:
        name, _, case = n.removeprefix("tests/toporlogy/").partition("[")
        cases.setdefault(name, []).append(case.removesuffix("]"))
    return "<br>".join(f"`{name}`" if c == [""] else f"`{name}[{']`, `['.join(c)}]`" for name, c in cases.items())


def render_closed(data: dict[str, Any], still: int) -> str:
    closed = data["closed"]
    count = {k: sum(e["as"] == k for e in closed) for k in data["kinds"]}
    L = ["# Kapanan kayıtlar (üretilmiş dosya; kaynak `docs/vv_kapanan.json`)", "",
         "Eskiden [`docs/vv_kutugu.md`](vv_kutugu.md)'de duran, yani kayıtlı sınırını tutmayan denetimler. Bir kayıt "
         "sınırı gevşetilerek kapanmaz; ne istendiği, ne ölçüldüğü ve bugün yerini hangi testin tuttuğu burada kalır. "
         "`tests/toporlogy/test_catalog_ledger.py` adı geçen testlerin var olduğunu ve xfail olmadığını denetler. Bu kapanışlarla değişen varsayılanlar: [`degisen_varsayilanlar.md`](degisen_varsayilanlar.md). "
         f"Kaldırılan testlerin son hâli `{data['last_seen']}` işlemesindedir.", "",
         f"{len(closed)} kayıt kapandı, {still} kayıt açık.", "", "| Nasıl kapandı | Kayıt | Anlamı |", "|:---|---:|:---|",
         *(f"| {name} | {count[k]} | {what} |" for k, (name, what) in data["kinds"].items())]
    for k, (name, _) in data["kinds"].items():
        L += ["", f"## {name}", "", "| Eski denetim | Ne istendi, ne ölçüldü | Neden kapandı | Bugünkü testler | Kayıt |",
              "|:---|:---|:---|:---|:---|"]
        for e in closed:
            if e["as"] == k:
                now = "kendisi" if e["now"] == [e["nodeid"]] else _short(e["now"])
                L.append(f"| `{e['nodeid'].removeprefix('tests/toporlogy/')}` | {e['registered']} | {e['why']} | {now} | "
                         f"{e['record']} |")
    return "\n".join(L) + "\n"


BLOCK = re.compile(r"\n*<!-- vv_kapanan: generated -->.*?<!-- /vv_kapanan -->\n*", re.S)
AFTER = {False: ("What became of the misses", "Registered checks of this page that did not hold, and how they were closed. The reasons",
                               "Check", "Closed as", "What holds now", "itself", {"fixed": "method fixed", "corrected": "check corrected", "finding": "finding"}),
         True: ("Tutmayan denetimlerin sonrası", "Bu sayfadaki, sınırını tutmamış kayıtlı denetimler ve nasıl kapandıkları. Nedenleri",
                            "Denetim", "Nasıl kapandı", "Bugün tutan", "kendisi", {"fixed": "yöntem düzeldi", "corrected": "denetim düzeltildi", "finding": "bulgu"})}


def with_aftermath(record: str) -> str:
    """The page of a record with the table of its closed misses at the end."""
    path, mine = REPO / record, [e for e in register()["closed"] if e["record"] == record]
    text = BLOCK.sub("\n", path.read_text(encoding="utf-8")).rstrip("\n")
    title, said, *head, itself, how = AFTER[sum(text.count(c) for c in "ışğ") > 0.005 * len(text)]                     # in the language of the page
    up = "../" * (record.count("/") - 1)
    L = ["<!-- vv_kapanan: generated -->", f"## {title} ({max(e['date'] for e in mine)})", "",
         f"{said}: [`docs/vv_kapanan.md`]({up}vv_kapanan.md).", "", f"| {' | '.join(head)} |", "|:---|:---|:---|"]
    for e in mine:
        now = itself if e["now"] == [e["nodeid"]] else _short(e["now"])
        L.append(f"| `{e['nodeid'].removeprefix('tests/toporlogy/')}` | {how[e['as']]} | {now} |")
    return text + "\n\n" + "\n".join([*L, "<!-- /vv_kapanan -->"]) + "\n"


def pages() -> dict[Path, str]:
    return {RENDERED: render(ledger()), CLOSED_PAGE: render_closed(register(), len(ledger()["xfail"])),
            **{REPO / r: with_aftermath(r) for r in sorted({e["record"] for e in register()["closed"]})}}


def test_records_say_what_became_of_their_misses() -> None:
    stale = [p.name for p, text in pages().items() if p.read_text(encoding="utf-8") != text]
    assert not stale, f"python tests/toporlogy/test_catalog_ledger.py --write: {stale}"


@pytest.mark.parametrize("page", [RENDERED.name, CLOSED_PAGE.name])
def test_rendered_page_is_current(page: str) -> None:
    text = next(t for p, t in pages().items() if p.name == page)
    assert (REPO / "docs" / page).read_text(encoding="utf-8") == text, \
        f"docs/{page} is stale: python tests/toporlogy/test_catalog_ledger.py --write"


if __name__ == "__main__":
    if "--write" not in sys.argv:
        sys.exit(f"usage: python {Path(__file__).name} --write")
    for path, text in pages().items():
        path.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {len(pages())} pages")


# ---------------------------------------------------------------------------------------------------------- links
def test_links_of_the_pages_lead_to_files_of_the_repository() -> None:
    """A page that is there on one machine only is no page: what .gitignore leaves out has to be let in by name."""
    said = subprocess.run(["git", "ls-files", "-z"], cwd=REPO, capture_output=True, check=False).stdout if (REPO / ".git").exists() else b""
    kept, lost = set(said.decode("utf-8").split("\0")), []
    for page in [REPO / "README.md", *(p for d in ("docs", "examples", "research") for p in (REPO / d).rglob("*.md"))]:
        for to in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", page.read_text(encoding="utf-8")):
            if re.match(r"[a-z]+:", to):
                continue
            at = (page.parent / to).resolve()
            if not at.exists() or (len(kept) > 100 and at.is_file() and at.relative_to(REPO).as_posix() not in kept):
                lost.append(f"{page.relative_to(REPO)}: {to}")
    assert not lost, lost


# ---------------------------------------------------------------------------------------------- risk coverage matrix
def test_every_test_file_is_classified() -> None:
    import _vv_layers as R
    files = {p.name for p in HERE.glob("test_*.py")}
    assert not files - set(R.FILE_LAYERS), f"add these test files to _vv_layers.FILE_LAYERS: {sorted(files - set(R.FILE_LAYERS))}"
    assert not set(R.FILE_LAYERS) - files, f"stale entries in _vv_layers.FILE_LAYERS: {sorted(set(R.FILE_LAYERS) - files)}"
    for f, layers in R.FILE_LAYERS.items():
        assert layers and set(layers) <= set(R.LAYERS), f


def test_rendered_risk_matrix_is_current() -> None:
    import _vv_layers as R
    assert R.OUT.read_text(encoding="utf-8") == R.render(), \
        "docs/vv_risk_kapsam.md is stale: python tests/toporlogy/_vv_layers.py --write"
