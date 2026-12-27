"""The claims of the library as contracts that YKN runs, records and judges (https://github.com/ayberkdt/YKN)::

    python -m toporlogy.configuration.ykn_contracts --write science     # after a change of the claims or references
    ykn test                                                            # runs their tests, says what is shown
    ykn verification case --about toporlogy.claims.heat_in_parts --output case.html

There is one table of claims (:mod:`toporlogy.configuration.claims`), and this module writes it in YKN's words:

* a claim becomes a method contract ``science/claims/<id>.method.json``: the code it speaks of, its sources, its
  assumptions as conditions, what it does not show as a limitation;
* **its scope is the list of its checks**, each a test with its case. A sentence such as "plane cantilevers" is not a
  set that a program can go through, the checks are. YKN calls the claim shown once every one of them has passed on the
  code of today, everything that code calls included;
* a test gets its mark when it is collected (``tests/toporlogy/conftest.py``), so the test files do not know YKN;
* tests that measure an order of convergence or the quality of an error estimate hand over their raw numbers, and YKN
  judges those again instead of trusting the test.

Assumptions are conditions with one name in every contract (:mod:`toporlogy.configuration.assumptions`), and every
function that names its sources has a contract in ``science/sources``: ``ykn impact A.small_displacements`` and
``ykn impact REF-WOHLMUTH-2000`` say what falls with an assumption or with a source. ``science/references.json`` has the
bibliography; ``ykn refs verify --online`` compares it with Crossref.
"""
from __future__ import annotations

import argparse
import importlib
import inspect
import json
import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from toporlogy.configuration.assumptions import ASSUMPTIONS
from toporlogy.configuration.claims import CLAIMS, Claim, Evidence
from toporlogy.configuration.ykn import Citation, citations
from toporlogy.references import REFERENCES, Reference

__all__ = ["CONDITIONS", "citation_contracts", "claim_marks", "method_contracts", "reference_store", "write_contracts"]

ORACLES = {"analytic": "exact_solution", "mms": "manufactured_solution", "published": "independent_implementation",
           "external_solver": "independent_implementation", "gradient": "none", "experimental": "experimental",
           "internal_oracle": "none"}
"""Kind of evidence → where YKN is told that the expected value comes from. A derivative checked by differences of the
same code has no source outside of it."""


def _check(node: str) -> str:
    return node.rsplit("/", 1)[-1]


def _kind(e: Evidence) -> str:
    if e.study:
        return "convergence_study"
    return "independent_numerical_test" if e.kind == "external_solver" and e.shares is not None else "code_test"


def claim_marks(claims: Iterable[Claim] = CLAIMS) -> dict[str, list[tuple[str, dict[str, Any]]]]:
    """Node id of a test → (claim, arguments of the mark ``ykn_claim``) for every claim that rests on it."""
    out: dict[str, list[tuple[str, dict[str, Any]]]] = {}
    for c in claims:
        for e in c.evidence:
            oracle: dict[str, Any] = {"kind": ORACLES[e.kind], "revision": e.record}
            if _kind(e) == "independent_numerical_test":
                oracle["shared_dependencies"] = list(e.shares or ())
            for node in e.nodes():
                out.setdefault(node, []).append((f"toporlogy.claims.{c.id}#main", {
                    "kind": _kind(e), "scope": {"check": {"set": [_check(node)]}}, "oracle": oracle}))
    return out


def _symbols(code: Iterable[str], most: int = 32) -> list[str]:
    """Functions of the code of a claim. A class stands for its public methods, a module for what it defines and
    exports, its functions first. YKN adds everything that these call (``static-dependencies``)."""
    first: list[str] = []
    later: list[str] = []
    for x in code:
        module, _, name = x.partition(":")
        m = importlib.import_module(module)
        names = [name] if name else getattr(m, "__all__", None) or [n for n in vars(m) if not n.startswith("_")]
        for n in names:
            obj = getattr(m, n, None)
            if inspect.isfunction(obj) and inspect.unwrap(obj).__module__ == module:
                first.append(f"{module}.{n}")
            elif inspect.isclass(obj) and obj.__module__ == module:
                methods = [k for k, v in vars(obj).items()
                           if inspect.isfunction(getattr(v, "__func__", v)) and _written(v, module)
                           and not k.startswith("_")]
                (first if name else later).extend(f"{module}.{n}.{k}" for k in methods)
    return list(dict.fromkeys([*first, *later]))[:most]


def _written(f: Any, module: str) -> bool:
    """The method stands in the source of the class (a dataclass gets some that do not)."""
    f = inspect.unwrap(getattr(f, "__func__", f))
    return f.__module__ == module and not f.__code__.co_filename.startswith("<")


def reference_id(key: str) -> str:
    return "REF-" + "-".join(x for x in key.upper().split("_") if x)


def _pieces(text: str, size: int) -> list[str]:
    """The text in parts of at most ``size`` characters, cut between sentences."""
    out = [""]
    for s in re.split(r"(?<=\.) ", text):
        out = [*out, s] if len(out[-1]) + len(s) + 1 > size else [*out[:-1], f"{out[-1]} {s}".strip()]
    return [s[:size] for s in out if s]


CONDITIONS = {"idealization": "analytic", "truncation": "analytic", "law": "empirical", "hypothesis": "empirical",
              "condition": "intended_use"}
"""Basis of an assumption → YKN's word for how one can tell whether it holds: by a derivation, against data, or by a
person who knows the case."""


def _condition(name: str, else_named: str) -> dict[str, Any]:
    """An assumption as a condition of YKN. One of the register has the same name in every contract, so
    ``ykn impact A.<name>`` finds all that rests on it; a sentence gets the name of its claim."""
    if name not in ASSUMPTIONS:
        return {"id": f"A.{else_named}", "kind": "analytic", "description": name[:500], "checker": None}
    a = ASSUMPTIONS[name]
    return {"id": f"A.{name}", "kind": CONDITIONS[a.basis], "description": f"{a.says} Otherwise: {a.otherwise}"[:500],
            "checker": None}


def method_contracts(claims: Iterable[Claim] = CLAIMS) -> dict[str, dict[str, Any]]:
    """File name → contract of every claim (module notes)."""
    out = {}
    for c in claims:
        name = f"toporlogy.claims.{c.id}"
        kinds = sorted({_kind(e) for e in c.evidence})
        need: dict[str, Any] = {"kind": kinds[0]} if len(kinds) == 1 else {"any_of": [{"kind": k} for k in kinds]}
        out[f"{c.id}.method.json"] = {
            "schema_version": "1.3", "method_id": name, "summary": c.equation[:500],
            "implementations": [{"symbol": s} for s in _symbols(c.code)],
            "citations": [{"reference_id": reference_id(s.key), "locator": None, "review": "pending",
                           "relation": "background", "note": f"reading: {s.read}"} for s in c.sources],
            "conditions": [_condition(a, f"{c.id}_{i}") for i, a in enumerate(c.assumptions, 1)],
            "limitations": _pieces(f"Shown for: {c.scope}. Not shown: {c.not_shown}", 500),
            "required_claims": [{"claim_id": f"{name}#main", "proposition": c.statement[:1000],
                                 "scope": {"check": {"set": [_check(n) for n in c.nodes()]}}, "requirement": need}]}
    return out


def citation_contracts() -> dict[str, dict[str, Any]]:
    """File name → contract of every object that names its sources (:func:`toporlogy.references.cite`): what
    ``ykn impact REF-…`` and ``ykn why FUNCTION`` need. A source that was read is one the code ``implements``; one that
    was not is ``background``, for nobody here can say that the source has this equation. Every link stays ``pending``
    until a person has compared the two. YKN sees public functions only: a citation at ``__init__`` or ``__call__``
    goes to the public methods of its class, and to nothing if there are none."""
    said: dict[str, Citation] = {}
    for c in citations():
        owner = c.name.rsplit(".", 1)[0] if c.name.rsplit(".", 1)[1].startswith("__") else c.name
        old = said.get(owner)
        said[owner] = c if old is None else Citation(owner, tuple(dict.fromkeys([*old.keys, *c.keys])), old.summary,
                                                     {**c.notes, **old.notes})
    out = {}
    for owner, c in said.items():
        symbols = _symbols([":".join(owner.rsplit(".", 1))]) if _is_top(owner) else [owner]
        if not symbols:
            continue
        name = ".".join(re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", x).lower() for x in owner.split("."))
        name = "toporlogy.sources." + "_".join(name.removeprefix("toporlogy.").split("."))
        out[f"{name.removeprefix('toporlogy.sources.')}.method.json"] = {
            "schema_version": "1.3", "method_id": name, "summary": (c.summary or owner)[:200],
            "implementations": [{"symbol": s} for s in symbols],
            "citations": [{"reference_id": reference_id(k), "locator": None, "review": "pending",
                           "relation": "implements" if REFERENCES[k].read in ("read", "parts read") else "background",
                           "note": f"{c.notes[k] + '; ' if k in c.notes else ''}reading: {REFERENCES[k].read}"[:500]}
                          for k in c.keys]}
    return out


def _is_top(name: str) -> bool:
    """Whether ``name`` is an object of a module and not a member of a class."""
    try:
        importlib.import_module(name.rsplit(".", 1)[0])
    except ImportError:
        return False
    return True


def _entry(r: Reference) -> dict[str, Any]:
    text = r.authors.replace(" and ", ", ")
    if "(eds" in text or "(ed" in text or "," not in text:
        authors = [r.authors]
    else:
        authors = [a.strip() for a in text.split(",") if a.strip()]
    ids = {k: v for k, v in (("doi", r.doi), ("url", r.url)) if v and (k == "doi" or v.startswith("https://"))}
    preprint = re.search(r"arXiv:(\d{4}\.\d{4,5})", r.publisher)
    if preprint is not None:
        ids["arxiv"] = preprint[1]
    volume = re.search(r"\d+\(\d+|\d+, \d+[-–]\d+", r.publisher)
    return {"schema_version": "1.0", "reference_id": reference_id(r.key), "aliases": [r.key],
            "kind": "article" if r.doi and volume else "other", "title": r.title[:500], "authors": authors[:200],
            "year": r.year if 1500 <= r.year <= 2100 else None, "edition": r.edition[:80] or None, "identifiers": ids,
            "license": None, "bibliographic_check": {"status": "unchecked", "checked_at": None, "source": None}}


def reference_store() -> list[dict[str, Any]]:
    """The entries of the bibliography that something names (:func:`~toporlogy.configuration.bibliography
    .used_references`). ``unchecked``: nobody has compared it with a register yet."""
    from toporlogy.configuration.bibliography import used_references
    return [_entry(REFERENCES[k]) for k in used_references()]


def _files(claims: Iterable[Claim]) -> dict[str, str]:
    def text(x: Any) -> str:
        return json.dumps(x, indent=1, ensure_ascii=False) + "\n"
    return {**{f"claims/{k}": text(v) for k, v in method_contracts(claims).items()},
            **({f"sources/{k}": text(v) for k, v in citation_contracts().items()} if claims is CLAIMS else {}),
            "references.json": text(reference_store())}


def write_contracts(folder: Path, claims: Iterable[Claim] = CLAIMS, write: bool = True) -> list[str]:
    """Write the files (module notes) and return the names of those that were not up to date. ``write=False`` only
    looks. With the ``claims`` of another project there are no contracts for the sources of this library."""
    want = _files(claims)
    there = {p.relative_to(folder).as_posix() for d in ("claims", "sources")
             for p in (folder / d).glob("*.method.json")}
    old = [name for name, text in want.items()
           if not (folder / name).is_file() or (folder / name).read_text(encoding="utf-8") != text]
    gone = sorted(there - set(want))
    if write:
        for d in ("claims", "sources"):
            (folder / d).mkdir(parents=True, exist_ok=True)
        for name in gone:
            (folder / name).unlink()
        for name in old:
            (folder / name).write_text(want[name], encoding="utf-8", newline="\n")
    return [*old, *gone]


def _command(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="python -m toporlogy.configuration.ykn_contracts", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", metavar="FOLDER", type=Path, help="write the contracts and the bibliography")
    g.add_argument("--check", metavar="FOLDER", type=Path, help="exit with 1 if they are not up to date")
    a = p.parse_args(argv)
    names = write_contracts(a.write or a.check, write=a.write is not None)
    print("\n".join(names) if names else "up to date")
    return int(bool(names) and a.check is not None)


if __name__ == "__main__":
    raise SystemExit(_command())
