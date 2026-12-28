"""Every citation and every main claim of the library as notes for YKN (https://github.com/ayberkdt/YKN).

A note is one file ``<id>@<rev>.md`` with a JSON header; ``ykn check --store FOLDER`` reads the folder, ``ykn why ID``
says what a note rests on. YKN is not needed to write them.

* a reference that was read is an ``axiom`` taken from a source. One that was not read is an ``axiom`` with the basis
  assumption, for nobody here can say that the source has it (rule SSS-MEM-006 of YKN);
* an assumption of the register (:mod:`toporlogy.configuration.assumptions`) is one ``axiom`` for all claims;
* an object decorated with :func:`toporlogy.references.cite` is a ``method`` that uses its references;
* the equation of a claim is a ``definition``, a module a ``method``, a test with its number an ``observation``, the
  claim itself a ``result``. It pins the revisions of the last confirmed run (:mod:`toporlogy.configuration.claims`). If
  the code is another one today, its current revision is one higher, and YKN finds the claim stale by itself.
"""
from __future__ import annotations

import importlib
import inspect
import json
import pkgutil
import re
import warnings
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import toporlogy
from toporlogy.configuration.assumptions import ASSUMPTIONS
from toporlogy.configuration.claims import CLAIMS, Claim, claim_state, confirmed_run, module_digest, test_digest
from toporlogy.references import REFERENCES

__all__ = ["Citation", "citations", "write_ykn", "ykn_notes"]


@dataclass(frozen=True)
class Citation:
    """An object of the library that names its sources."""

    name: str                       # dotted path of the object
    keys: tuple[str, ...]
    summary: str                    # first sentence of its documentation
    notes: Mapping[str, str] = field(default_factory=dict)       # key → what the code says it takes from there


def citations() -> list[Citation]:
    """Every object decorated with ``cite``, found by importing all modules of the package that can be imported."""
    out: dict[str, Citation] = {}

    def add(name: str, obj: Any) -> None:
        inner = getattr(obj, "__func__", None) or getattr(obj, "fget", None) or obj
        keys = vars(inner).get("__references__") if hasattr(inner, "__dict__") else None
        if keys:
            text = (inspect.getdoc(inner) or "").split("\n\n")[0].split("\n")
            out[name] = Citation(name, tuple(keys), " ".join(s.strip() for s in text)[:300],
                                 dict(vars(inner).get("__reference_notes__", {})))
    for info in pkgutil.walk_packages(toporlogy.__path__, "toporlogy."):
        if info.name.rsplit(".", 1)[-1].startswith("__"):
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                module = importlib.import_module(info.name)
        except ImportError:
            continue
        for name, obj in list(vars(module).items()):
            if getattr(obj, "__module__", None) != info.name:
                continue
            add(f"{info.name}.{name}", obj)
            if inspect.isclass(obj):
                for member, value in vars(obj).items():
                    add(f"{info.name}.{name}.{member}", value)
    return sorted(out.values(), key=lambda c: c.name)


def _segment(s: str) -> str:
    s = re.sub(r"[^a-z0-9_]", "_", s.lower()).strip("_")
    return s if s[:1].isalpha() else f"n{s}"


def _reference_id(key: str) -> str:
    return "REF-" + "-".join(x for x in key.upper().split("_") if x)


def ykn_notes(run: Mapping[str, Any] | None = None, root: Path | None = None, claims: Iterable[Claim] = CLAIMS,
              cited: Iterable[Citation] | None = None) -> list[dict[str, Any]]:
    """All notes: references, cited objects, and the chain of each claim (module notes)."""
    run = confirmed_run() if run is None else run
    claims, cited = tuple(claims), citations() if cited is None else list(cited)
    notes: list[dict[str, Any]] = []

    def note(name: str, kind: str, statement: str, rev: int = 1, **more: Any) -> str:
        notes.append({"id": name, "kind": kind, "rev": rev, "statement": statement[:4000],
                      **{k: v for k, v in more.items() if v}})
        return f"{name}@{rev}"
    used = {k for c in cited for k in c.keys} | {s.key for c in claims for s in c.sources}
    source = {k: note(f"toporlogy.source.{_segment(k)}", "axiom", f"Used from: {REFERENCES[k].format()}"
                      + (f" Note of the library: {REFERENCES[k].note}." if REFERENCES[k].note else "")
                      + f" Reading: {REFERENCES[k].read}.",
                      basis="source" if REFERENCES[k].read in ("read", "parts read") else "assumption",
                      sources=[_reference_id(k)]) for k in sorted(used)}
    taken: set[str] = set()
    for c in cited:
        path = [_segment(x) for x in c.name.split(".")][1:]
        name = ".".join(["toporlogy", "cited", *path[:-3], "_".join(path[-3:-1]), path[-1]] if len(path) > 4 else
                        ["toporlogy", "cited", *path])
        while name in taken:
            name += "_"
        taken.add(name)
        note(name, "method", f"{c.name}: {c.summary}", uses=[source[k] for k in c.keys])
    given = {a: note(f"toporlogy.assumption.{a}", "axiom", f"{ASSUMPTIONS[a].says} Otherwise: "
                     f"{ASSUMPTIONS[a].otherwise}", basis="assumption")
             for a in sorted({a for x in claims for a in x.assumptions if a in ASSUMPTIONS})}
    equation = {}
    for x in claims:
        taken_as_given = [given.get(a) or note(f"toporlogy.assumption.{x.id}_{i}", "axiom", a, basis="assumption")
                          for i, a in enumerate(x.assumptions, 1)]
        equation[x.id] = note(f"toporlogy.equation.{x.id}", "definition", f"{x.equation} (written in {x.written_in})",
                              uses=[*(source[s.key] for s in x.sources), *taken_as_given])
    for m in sorted({m for x in claims for m in x.modules()}):
        known = run["modules"].get(m, {"rev": 1, "digest": module_digest(m)})
        uses = [equation[x.id] for x in claims if m in x.modules()]
        name = f"toporlogy.code.{m.removeprefix('toporlogy.')}"
        note(name, "method", f"Module {m}, source digest {known['digest']}.", known["rev"], uses=uses)
        if module_digest(m) != known["digest"]:
            note(name, "method", f"Module {m}, source digest {module_digest(m)}; not confirmed by a run.",
                 known["rev"] + 1, uses=uses)
    for x in claims:
        pins = [equation[x.id]]
        pins += [f"toporlogy.code.{m.removeprefix('toporlogy.')}@{run['modules'].get(m, {'rev': 1})['rev']}"
                 for m in x.modules()]
        for i, e in enumerate(x.evidence, 1):
            rows = [run["tests"].get(n) for n in e.nodes()]
            rev = max([r["rev"] for r in rows if r], default=1)
            name = f"toporlogy.observation.{x.id}_{i}"
            text = f"{e.test} ({len(e.nodes())} case(s)), {e.kind}: {e.shows}: {e.number}; record {e.record}."
            pins.append(note(name, "observation", text, rev))
            if root is not None and any(r and r["digest"] != test_digest(n, root)
                                        for n, r in zip(e.nodes(), rows, strict=True)):
                note(name, "observation", f"{e.test} was changed and has not been confirmed since.", rev + 1)
        state = claim_state(x, run, root)
        gaps = [g for g in state.reasons if "not the code of the confirmed run" not in g
                and "not the test of the confirmed run" not in g]
        note(f"toporlogy.claim.{x.id}", "result", f"{x.statement} Shown for: {x.scope}. Not shown: {x.not_shown}",
             uses=pins, gaps=[g[:1000] for g in gaps[:32]])
    return notes


def write_ykn(folder: Path, notes: Iterable[Mapping[str, Any]]) -> int:
    """Write the notes as files that YKN reads; returns their number. The folder may hold only such files."""
    folder.mkdir(parents=True, exist_ok=True)
    other = [p.name for p in folder.iterdir() if not re.fullmatch(r"toporlogy\.[a-z0-9_.]+@[1-9]\d*\.md", p.name)]
    if other:
        raise ValueError(f"{folder} holds other files: {', '.join(sorted(other)[:3])}")
    for p in folder.iterdir():
        p.unlink()
    count = 0
    for n in notes:
        text = f"---\n{json.dumps(n, indent=1, ensure_ascii=False)}\n---\n\nWritten by toporlogy.configuration.ykn.\n"
        (folder / f"{n['id']}@{n['rev']}.md").write_text(text, encoding="utf-8", newline="\n")
        count += 1
    return count
