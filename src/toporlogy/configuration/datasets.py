"""Which measurements there are to compare with: a list of data sets with their source, licence and state
(``science/datasets.yaml``, ``docs/foundations/prereg/FD_V04_measured_data.md``).

A comparison with a measurement needs more than numbers: where they come from and whether they may be used, how the
specimens were held and loaded, how often a test was repeated, and which of them were kept away from a fit. An entry
says this **before** the numbers are looked at. The states are

* ``in use``: the numbers are in the repository (:func:`~toporlogy.optimization.measured_data.read_measured` reads them)
  and a test compares with them;
* ``ready``: the page of the data was read, the licence allows the use, and nothing but the download is missing;
* ``blocked``: something is in the way, and the entry says what.

:func:`check_files` tells whether downloaded files are those of the entry (size and checksum that the page gives).
:func:`spot_check` looks at a set in the repository: empty cells, the same specimen in a fit and in a comparison, a
scatter as large as the value, a number that cannot be right in its unit. Only measurements belong here; a set that was
calculated is refused.

    python -m toporlogy datasets [NAME] [--check FOLDER]
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.registry import ConfigError, suggest
from toporlogy.configuration.units import UnitError, parse_quantity
from toporlogy.optimization.measured_data import MeasuredData

__all__ = ["ACCESS", "FAMILIES", "STATES", "DatasetEntry", "check_files", "datasets_page", "read_datasets",
           "spot_check"]

FAMILIES = ("plate modal", "structure modal", "ply properties", "open hole laminate", "static metal", "cyclic metal",
            "crack growth", "sandwich bending", "acoustic tube", "aeroelastic")
STATES = ("in use", "ready", "blocked")
ACCESS = ("in the repository", "open", "open, licence not seen", "only the abstract seen", "refused")
NOT_SEEN = "not seen"
SEEN = ("none", "summary", "all")
_TEXTS = ("title", "licence", "read", "specimens", "conditions", "repeats", "uncertainty", "split", "compare_with")
_KEYS = (*_TEXTS, "family", "state", "access", "link", "checked", "kind", "measured", "numbers_seen", "blocker",
         "folder", "tests", "files", "notes")
# what a number of a set can be, in SI units: far outside of it a unit was misread
_LIKELY = {"E": (1e8, 1e12), "G": (1e7, 5e11), "nu": (-0.5, 0.6), "strength": (1e5, 1e10), "stress": (1e5, 1e10),
           "yield": (1e5, 1e10), "ultimate": (1e5, 1e10), "diameter": (0.0, 1.0), "width": (1e-4, 10.0),
           "thickness": (1e-6, 1.0), "n": (1.0, 1e4), "cv": (0.0, 1.0)}


@dataclass(frozen=True)
class DatasetEntry:
    """One data set (module notes). ``measured``: quantity → unit; ``files``: name → (bytes or None, "md5:…" or
    None)."""

    name: str
    family: str
    state: str
    access: str
    title: str
    link: str
    licence: str
    checked: datetime.date
    read: str
    measured: Mapping[str, str]
    specimens: str
    conditions: str
    repeats: str
    uncertainty: str
    numbers_seen: str
    split: str
    compare_with: str
    blocker: str = ""
    folder: str = ""
    tests: tuple[str, ...] = ()
    files: Mapping[str, tuple[int | None, str | None]] | None = None
    notes: str = ""


def _entry(name: str, v: Any, today: datetime.date, errors: list[tuple[str, str]]) -> DatasetEntry | None:
    at = f"sets.{name}"
    if not isinstance(v, Mapping):
        errors.append((at, "a mapping is required"))
        return None
    before = len(errors)

    def bad(key: str, message: str) -> None:
        errors.append((f"{at}.{key}", message))
    for k in v:
        if k not in _KEYS:
            bad(str(k), f'unknown key "{k}"{suggest(str(k), _KEYS)}')
    for k in _TEXTS:
        if not isinstance(v.get(k), str) or len(v[k].strip()) < 3:
            bad(k, "a text is required; what the source does not say is \"not stated\"")
    for k, words in (("family", FAMILIES), ("state", STATES), ("access", ACCESS), ("numbers_seen", SEEN)):
        if v.get(k) not in words:
            bad(k, f"one of {', '.join(words)}, got {v.get(k)!r}")
    if v.get("kind") != "experiment":
        bad("kind", f"only measurements are listed here (kind: experiment), got {v.get('kind')!r}")
    if not re.match(r"https://\S+$", str(v.get("link"))):
        bad("link", f"a link with https:// is required, got {v.get('link')!r}")
    if not isinstance(v.get("checked"), datetime.date) or v["checked"] > today:
        bad("checked", f"the day on which the source was looked at, not later than today, got {v.get('checked')!r}")
    measured = v.get("measured")
    if not isinstance(measured, Mapping) or not measured:
        bad("measured", "quantity: unit, at least one")
        measured = {}
    for q, u in measured.items():
        try:
            if u not in ("1", "not stated"):                                              # 1: a number without a unit
                parse_quantity(f"1 {u}")
        except (UnitError, ValueError) as e:
            bad(f"measured.{q}", str(e))
    state, licence = v.get("state"), str(v.get("licence"))
    if state in ("in use", "ready") and licence.startswith(NOT_SEEN):
        bad("licence", f'a set that is "{state}" needs a licence that was seen')
    if state == "ready" and v.get("access") != "open":
        bad("access", 'a set that is "ready" has open access')
    if state == "blocked" and len(str(v.get("blocker") or "").strip()) < 8:
        bad("blocker", 'a set that is "blocked" says what is in the way')
    if state == "in use" and not (v.get("folder") and v.get("tests")):
        bad("folder", 'a set that is "in use" has a folder in the repository and tests')
    if state != "in use" and (v.get("folder") or v.get("access") == "in the repository"):
        bad("folder", "only a set that is in use lies in the repository")
    files = {}
    for f, w in (v.get("files") or {}).items():
        size, code = (w or {}).get("bytes"), (w or {}).get("sum")
        if code is not None and not re.fullmatch(r"(md5:[0-9a-f]{32}|sha256:[0-9a-f]{64})", str(code)):
            bad(f"files.{f}.sum", f"md5:… or sha256:…, got {code!r}")
        files[str(f)] = (size, code)
    if len(errors) > before:
        return None
    said: dict[str, Any] = {k: v[k].strip() for k in _TEXTS}
    said |= {k: v[k] for k in ("family", "state", "access", "link", "checked", "numbers_seen")}
    said |= {k: str(v.get(k) or "").strip() for k in ("blocker", "folder", "notes")}
    return DatasetEntry(name=name, measured={str(q): str(u) for q, u in measured.items()}, files=files,
                        tests=tuple(v.get("tests") or ()), **said)


def read_datasets(path: str | Path = "science/datasets.yaml", today: datetime.date | None = None
                  ) -> dict[str, DatasetEntry]:
    """Read and check the list; every problem with its place in one :class:`ConfigError`."""
    import yaml
    raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    if not isinstance(raw, Mapping) or not isinstance(raw.get("sets"), Mapping) or not raw["sets"]:
        raise ConfigError("a mapping with the entry sets: {name: {…}} is required", "sets")
    errors: list[tuple[str, str]] = []
    day = today or datetime.date.today()
    found = [_entry(str(k), v, day, errors) for k, v in raw["sets"].items()]
    if errors:
        raise ConfigError(errors)
    return {e.name: e for e in found if e is not None}


def check_files(entry: DatasetEntry, folder: str | Path) -> dict[str, str]:
    """File → ``"as listed"``, ``"other content"``, ``"missing"`` or ``"no checksum known"`` for downloaded files."""
    out = {}
    for name, (size, code) in (entry.files or {}).items():
        p = Path(folder) / name
        if not p.is_file():
            out[name] = "missing"
            continue
        if code is None:
            same = size is None or p.stat().st_size == size
            out[name] = "no checksum known" if same else "other content"
            continue
        kind, _, digits = code.partition(":")
        with open(p, "rb") as f:
            out[name] = "as listed" if hashlib.file_digest(f, kind).hexdigest() == digits else "other content"
    return out


def spot_check(d: MeasuredData) -> list[str]:
    """What is odd in a set, in words; an empty list if nothing is."""
    out = []
    numbers = {k: d.column(k) for k in d.names[0]}
    texts = {k: d.text(k) for k in d.names[1] if k != "note"}
    note = d.text("note") if "note" in d.names[1] else ("",) * len(d)
    gone = np.mean([np.isnan(v) for v in numbers.values()], axis=0) > 0.5 if numbers else np.zeros(len(d), bool)
    for i in np.flatnonzero(gone).tolist():
        out.append(f"row {i + 1} has no result: {note[i] or 'no reason is given'}")
    for k, v in numbers.items():
        empty = int(np.isnan(v[~gone]).sum())
        if empty:
            out.append(f"{k}: {empty} of {int((~gone).sum())} cells are empty")
        first = re.split(r"[ _\d]", k)[0]
        lo, hi = _LIKELY.get(k, _LIKELY.get(first, (-np.inf, np.inf)))
        if k.split()[-1] == "sd" or k.startswith("sd"):
            continue
        wrong = v[(v < lo) | (v > hi)]
        if len(wrong):
            out.append(f"{k}: {wrong[0]:.4g} (SI) is not a likely value; is the unit right?")
    pairs = [(k, k[:-3]) for k in numbers if k.endswith(" sd") and k[:-3] in numbers]
    pairs += [("sd", k) for k in ("value", "strength") if "sd" in numbers and k in numbers]
    for sd, k in pairs:
        ratio = numbers[sd] / np.abs(numbers[k])
        if np.nanmax(ratio, initial=0.0) > 0.5:
            out.append(f"{k}: the scatter reaches {100 * np.nanmax(ratio):.0f} % of the value")
    seen: dict[tuple[Any, ...], tuple[int, str]] = {}
    for i, role in enumerate(d.roles):
        key = (*(t[i] for t in texts.values()), *(float(np.nan_to_num(v[i], nan=-1e300)) for v in numbers.values()))
        if key in seen:
            j, other = seen[key]
            out.append(f"rows {j + 1} and {i + 1} are the same" + (
                f", one for {other} and one for {role}: the comparison would see what the fit saw" if other != role
                else ""))
        seen.setdefault(key, (i, role))
    return out


def datasets_page(entries: Mapping[str, DatasetEntry]) -> str:
    """The list as a page (Turkish), made from the file."""
    say = {"in use": "kullanılıyor", "ready": "hazır, indirilmedi", "blocked": "engelli"}
    out = ["# Ölçüm verileri", "", "Bu sayfa `science/datasets.yaml` dosyasından üretilir (`python -m "
           "toporlogy.configuration.datasets --write docs/foundation_plan/DATASETS.md`); elle değiştirmeyin. "
           "Görev: [V04](../foundations/prereg/FD_V04_measured_data.md).", "",
           "| Ad | Aile | Durum | Ölçülen | Lisans | Kaynak | Sayılar görüldü mü | Ne ile karşılaştırılacak |",
           "|:---|:---|:---|:---|:---|:---|:---|:---|"]
    seen = {"none": "hayır", "summary": "yalnız özet", "all": "evet"}
    for e in sorted(entries.values(), key=lambda e: (STATES.index(e.state), e.family, e.name)):
        what = ", ".join(f"{q} ({u})" if u not in ("1", "not stated") else q for q, u in e.measured.items())
        licence = "görülmedi" if e.licence.startswith(NOT_SEEN) else e.licence
        code = f"`{e.compare_with}`" if re.fullmatch(r"[\w/.]+\.py:\w+", e.compare_with) else e.compare_with
        out.append(f"| {e.name} | {e.family} | {say[e.state]} | {what} | {licence} | [{e.title}]({e.link}) | "
                   f"{seen[e.numbers_seen]} | {code} |")
    blocked = [e for e in entries.values() if e.blocker]
    if blocked:
        out += ["", "## Engeller", ""] + [f"- **{e.name}:** {e.blocker}" for e in blocked]
    return "\n".join(out) + "\n"


def _write(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="write the page of the data sets")
    p.add_argument("--file", default="science/datasets.yaml")
    p.add_argument("--write", metavar="PAGE", required=True)
    a = p.parse_args(argv)
    Path(a.write).write_text(datasets_page(read_datasets(a.file)), encoding="utf-8")
    print(f"wrote {a.write}")
    return 0


if __name__ == "__main__":
    raise SystemExit(_write())
