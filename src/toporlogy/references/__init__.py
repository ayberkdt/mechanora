"""Bibliography registry and the :func:`cite` decorator.

Every formula, coefficient or benchmark taken from the literature is tied to a key of
:data:`REFERENCES`. Decorating a function with :func:`cite` does three things:

* checks at import time that every key exists (a typo fails loudly, not silently);
* stores the keys in ``obj.__references__`` and the note in ``obj.__reference_notes__`` for tools and tests;
* appends a NumPy-style ``References`` section to the docstring.

The registry is split by subject (``_core``, ``_aero``, ``_structures``, ``_composites``,
``_fem``, ``_fem_dynamics``, ``_optimization``, ``_cad``, ``_materials``); :data:`REFERENCES` merges them and rejects
duplicate keys; further ``_*.py`` registries shipped next to them are merged as well.

Example
-------
>>> from toporlogy.references import cite
>>> @cite("timoshenko_gere_1961", note="Eq. 2-4")
... def euler_load(E, I, L):
...     '''Pinned-pinned Euler buckling load.'''
...     return 3.141592653589793 ** 2 * E * I / L ** 2
>>> euler_load.__references__
('timoshenko_gere_1961',)
"""
from __future__ import annotations

import inspect
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any, TypeVar

__all__ = ["READING", "Reference", "REFERENCES", "cite", "references_of", "format_bibliography"]

T = TypeVar("T")

READING = ("read", "parts read", "abstract only", "not read", "no record")
"""How much of a source was read by whoever wrote the code that names it; "no record": nobody wrote it down."""


@dataclass(frozen=True)
class Reference:
    """One bibliographic entry.

    Attributes
    ----------
    key : str
        Stable identifier, ``firstauthor[_secondauthor]_year[suffix]`` in lower case.
    authors, title : str
        As printed on the source.
    year : int
        Publication year of the edition actually used.
    publisher : str
        Publisher, journal (with volume/pages) or issuing body.
    edition, doi, url, note : str
        Optional details. ``note`` records what the code uses from the source.
    read : str
        One of :data:`READING`. Only what was read is a source for an equation; the rest says whom an idea belongs to,
        and the equation is derived or tested here.
    """

    key: str
    authors: str
    year: int
    title: str
    publisher: str = ""
    edition: str = ""
    doi: str = ""
    url: str = ""
    note: str = ""
    read: str = "no record"

    def __post_init__(self) -> None:
        if self.read not in READING:
            raise ValueError(f"{self.key}: read must be one of {', '.join(READING)}, got {self.read!r}")

    def format(self) -> str:
        """Return a one-line citation (author-year style)."""
        parts = [f"{self.authors} ({self.year}). {self.title.rstrip('.')}."]
        for extra in (self.edition, self.publisher):
            if extra:
                parts.append(f"{extra.rstrip('.')}.")
        if self.doi:
            parts.append(f"doi:{self.doi}.")
        elif self.url:
            parts.append(f"<{self.url}>.")
        return " ".join(parts)


def _merge(groups: Iterable[Iterable[Reference]]) -> Mapping[str, Reference]:
    out: dict[str, Reference] = {}
    for group in groups:
        for ref in group:
            if ref.key in out:
                raise ValueError(f"duplicate reference key {ref.key!r}")
            if ref.key != ref.key.strip().lower() or " " in ref.key:
                raise ValueError(f"reference key must be lower-case without spaces: {ref.key!r}")
            out[ref.key] = ref
    return MappingProxyType(dict(sorted(out.items())))


_SUBJECTS = ("_core", "_aero", "_structures", "_composites", "_fem", "_fem_dynamics", "_optimization", "_cad",
             "_materials")


def _load() -> Mapping[str, Reference]:
    """Merge the subject registries plus any further ``_*.py`` registry shipped with optional application packages."""
    import importlib
    import pkgutil
    modules = [importlib.import_module(f"toporlogy.references.{m}") for m in _SUBJECTS]
    extra = sorted(i.name for i in pkgutil.iter_modules(__path__) if i.name.startswith("_") and i.name not in _SUBJECTS)
    modules += [importlib.import_module(f"toporlogy.references.{m}") for m in extra]
    return _merge(m.REFERENCES for m in modules)


REFERENCES: Mapping[str, Reference] = _load()


def cite(*keys: str, note: str = "") -> Callable[[T], T]:
    """Decorator attaching literature references to a function or class.

    Parameters
    ----------
    *keys : str
        Keys of :data:`REFERENCES`.
    note : str
        Where in the source (equation, table, section) the implementation comes from.

    Raises
    ------
    KeyError
        At decoration (import) time, if a key is unknown.
    """
    if not keys:
        raise ValueError("cite() needs at least one reference key")
    missing = [k for k in keys if k not in REFERENCES]
    if missing:
        raise KeyError(f"unknown reference key(s): {', '.join(missing)}")

    def deco(obj: T) -> T:
        existing: tuple[str, ...] = getattr(obj, "__references__", ())
        said = {**getattr(obj, "__reference_notes__", {}), **({k: note for k in keys} if note else {})}
        merged = existing + tuple(k for k in keys if k not in existing)
        lines = [f".. [{k}] {REFERENCES[k].format()}" for k in keys]
        if note:
            lines.append(f"   ({note})")
        doc = inspect.cleandoc(obj.__doc__ or "")
        header = "References\n----------"
        if header in doc:
            doc = doc + "\n" + "\n".join(lines)
        else:
            doc = (doc + "\n\n" if doc else "") + header + "\n" + "\n".join(lines)
        try:
            obj.__doc__ = doc
            obj.__references__ = merged  # type: ignore[attr-defined]
            obj.__reference_notes__ = said  # type: ignore[attr-defined]
        except (AttributeError, TypeError):           # pragma: no cover - builtins / slots
            pass
        return obj

    return deco


def references_of(obj: Any) -> tuple[Reference, ...]:
    """Return the :class:`Reference` objects attached to ``obj`` by :func:`cite`."""
    return tuple(REFERENCES[k] for k in getattr(obj, "__references__", ()))


def format_bibliography(keys: Iterable[str] | None = None) -> str:
    """Markdown bibliography of ``keys`` (default: all), sorted by key."""
    chosen = sorted(set(keys)) if keys is not None else list(REFERENCES)
    return "\n".join(f"- **[{k}]** {REFERENCES[k].format()}" + (f" — {REFERENCES[k].note}" if REFERENCES[k].note
                                                                    else "") for k in chosen)
