"""Which source is used where, and how much of it was read::

    python -m toporlogy.configuration.bibliography --write docs      # docs/kaynakca.md, docs/kaynakca.bib
    ykn refs verify --online --cache .science/refs                   # compares the DOIs with Crossref and DataCite
    ykn impact REF-WOHLMUTH-2000                                     # what rests on one source

A source is *used* when the code names it with :func:`toporlogy.references.cite`, when a claim rests on it, or when a
test, a record or a data file names its key. The bibliography is shared with other programs of the author; entries that
nothing here names stand on the shelf: they are not written into ``science/references.json`` and no statement of this
library rests on them.

Nothing here says that a source is right or that it exists. What a register knows of a DOI is asked by YKN, which needs
the network; a person who has read a source changes its ``read``.
"""
from __future__ import annotations

import argparse
import re
from collections.abc import Iterable, Mapping
from pathlib import Path

from toporlogy.configuration.claims import CLAIMS, repository
from toporlogy.configuration.ykn import citations
from toporlogy.references import READING, REFERENCES, Reference

__all__ = ["bibtex", "render_bibliography", "used_references", "write_bibliography"]

PLACES = {"tests": ("tests/toporlogy", "*.py"), "records": ("docs/foundations", "*.md"),
          "measurements": ("docs/olcumler", "*.md"), "data": ("science", "*.yaml"), "examples": ("examples", "*.yaml"),
          "notes": ("docs/structural_dynamics", "*.md"), "modules": ("src/toporlogy", "*.py")}
JOURNAL = re.compile(r"^(?P<journal>[^,]*?[^\d,\s])\.?,?\s+(?P<volume>\d+)(?:\((?P<number>[^)]+)\))?\s*[:,]\s*"
                     r"(?P<pages>[A-Za-z]?\d+(?:[-–][A-Za-z]?\d+)?)")
TURKISH = {"read": "okundu", "parts read": "bölümleri okundu", "abstract only": "yalnız özeti okundu",
           "not read": "okunmadı", "no record": "okunup okunmadığı yazılmamış"}


def used_references(root: Path | None = None) -> dict[str, list[str]]:
    """Key → the places that name it: objects of the code, ``claim <id>`` and, in a checkout, files."""
    out: dict[str, list[str]] = {}
    for c in citations():
        for k in c.keys:
            out.setdefault(k, []).append(c.name)
    for q in CLAIMS:
        for s in q.sources:
            out.setdefault(s.key, []).append(f"claim {q.id}")
    root = repository() if root is None else root
    if root is None:
        return dict(sorted(out.items()))
    names = "|".join(sorted(map(re.escape, REFERENCES), key=len, reverse=True))
    keys = re.compile(rf"(?<![\w-])({names})(?![\w-])")
    for folder, kind in PLACES.values():
        for f in sorted((root / folder).rglob(kind)):
            if "references" in f.parts or f.name in ("bibliography.py",):
                continue
            for k in sorted(set(keys.findall(f.read_text(encoding="utf-8")))):
                name = f.relative_to(root).as_posix()
                if not any(place.replace(".", "/").startswith(name.removeprefix("src/").removesuffix(".py"))
                           for place in out.get(k, ())):
                    out.setdefault(k, []).append(name)
    return dict(sorted(out.items()))


def bibtex(keys: Iterable[str]) -> str:
    """BibTeX of these entries. What the register has in one line (journal, volume, pages) is taken apart where it has
    that form; the reading of a source stands in ``annote``."""
    def one(r: Reference) -> str:
        m = JOURNAL.match(r.publisher)
        names = re.sub(r"\s*\((?:eds?\.?|editors?)\)", "", r.authors)
        people = " and ".join(p.strip() for p in re.split(r",| and ", names) if p.strip())
        fields = {"author": people, "title": "{" + r.title + "}", "year": str(r.year)}
        if m is not None:
            fields |= {"journal": m["journal"], "volume": m["volume"], "number": m["number"] or "",
                       "pages": re.sub("[-–]", "--", m["pages"])}
        elif r.publisher:
            fields["howpublished"] = r.publisher
        fields |= {"edition": r.edition, "doi": r.doi, "url": "" if r.doi else r.url, "annote": f"reading: {r.read}"}
        body = ",\n".join(f"  {k} = {{{_plain(v, k)}}}" for k, v in fields.items() if v)
        return f"@{'article' if m is not None else 'misc'}{{{r.key},\n{body}\n}}\n"
    return "\n".join(one(REFERENCES[k]) for k in sorted(set(keys)))


def _plain(v: str, field: str) -> str:
    return v if field in ("doi", "url", "title") else re.sub(r"([&%#_])", r"\\\1", v)


def render_bibliography(used: Mapping[str, list[str]]) -> str:
    """docs/kaynakca.md"""
    shelf = [k for k in REFERENCES if k not in used]
    count = {s: sum(REFERENCES[k].read == s for k in used) for s in READING}
    dois = sum(bool(REFERENCES[k].doi) for k in used)
    L = ["# Kaynakça: hangi kaynak nerede kullanılıyor, ne kadarı okundu", "",
         "Bu sayfa `python -m toporlogy.configuration.bibliography --write docs` ile yazılır, elle değiştirilmez.", "",
         f"Kütüphanenin andığı {len(used)} kaynak var. Bunların {count['read']} tanesi baştan sona, "
         f"{count['parts read']} tanesi bölüm bölüm okundu; {count['abstract only']} tanesinin yalnız özeti görüldü. "
         f"{count['not read']} tanesi okunmadı, {count['no record']} tanesi için ise okunup okunmadığı yazılmamış.", "",
         "**Okunmamış bir kaynak denklemin dayanağı değildir.** Fikrin kime ait olduğunu söyler; denklem kütüphanede "
         "yeniden türetilmiş ya da bağımsız bir sonuçla denenmiştir. Bir kaynağı okuduğunda "
         "`src/toporlogy/references/` altındaki kaydında `read` alanını değiştir.", "",
         f"Kaynakların {dois} tanesinin DOI'si var. DOI'lerin doğruluğu bir kayıtla karşılaştırılmadı: ağ erişimi olan "
         "bir bilgisayarda `ykn refs verify --online --cache .science/refs` bunu yapar, CI da haftada bir çalıştırır "
         "(`.github/workflows/sources.yml`). Aynı kayıtlar BibTeX olarak [kaynakca.bib](kaynakca.bib) dosyasında.", "",
         "| Kaynak | Okunma | Kullanıldığı yer |", "|:---|:---|:---|"]
    for k, places in used.items():
        r = REFERENCES[k]
        where = "; ".join(f"`{p}`" for p in places[:4]) + (f" ve {len(places) - 4} yer daha" if len(places) > 4 else "")
        note = f"<br>{r.note}" if r.note else ""
        L.append(f"| **{k}**: {r.format()}{note}".replace("|", "\\|").replace("\\| **", "| **", 1)
                 + f" | {TURKISH[r.read]} | {where} |")
    L += ["", f"## Rafta duranlar ({len(shelf)})", "",
          "Kaynakça yazarın başka programlarıyla ortaktır. Şunları bu depoda hiçbir şey anmıyor; hiçbir sonuç da "
          "onlara dayanmıyor:", "", ", ".join(f"`{k}`" for k in shelf) + "."]
    return "\n".join(L) + "\n"


def write_bibliography(folder: Path, write: bool = True) -> list[str]:
    """Write the page and the BibTeX file and return the names of those that were not up to date."""
    used = used_references(folder.resolve().parent)
    want = {"kaynakca.md": render_bibliography(used), "kaynakca.bib": bibtex(used)}
    old = [n for n, text in want.items() if not (folder / n).is_file()
           or (folder / n).read_text(encoding="utf-8") != text]
    if write:
        for n in old:
            (folder / n).write_text(want[n], encoding="utf-8", newline="\n")
    return old


def _command(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="python -m toporlogy.configuration.bibliography", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--write", metavar="FOLDER", type=Path, required=True)
    names = write_bibliography(p.parse_args(argv).write)
    print("\n".join(names) if names else "up to date")
    return 0


if __name__ == "__main__":
    raise SystemExit(_command())
