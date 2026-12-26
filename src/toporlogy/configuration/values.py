"""Kinds of values in files: numbers in a range, lists of numbers, words, tables of names.

A :class:`~toporlogy.configuration.registry.Param` may have one of them as its type. It is called with the value and
its place and returns plain data, or raises :class:`~toporlogy.configuration.registry.ConfigError` that names the place
and says what would be right::

    Param("radius", type=Number(above=0.0, unit="length"))        # "3 mm" -> 3.0;  -1 -> expected a number above 0
    Param("size", type=Numbers(3, Number(above=0.0)))             # [30, 20] -> needs 3 numbers, got 2

``Numbers(DIM)`` has one number for each direction of the part, ``Numbers(TURNS)`` one for each rotation (1 in the
plane, 3 in space); how many that are is known only when the part is known, see :func:`misfits`.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any

from toporlogy.configuration.registry import ConfigError, Param, join, suggest

__all__ = ["DIM", "DIRECTION", "ONE_OR_DIM", "TURNS", "Kind", "Name", "Number", "Numbers", "Rows", "Table", "Word",
           "Words", "axis_letters", "misfits"]

DIM, TURNS, ONE_OR_DIM = "dim", "turns", "one or dim"
LARGEST = 1e100
"""No length, stress or temperature is larger in any unit; squares and cubes of smaller numbers do not overflow."""


def _show(v: Any) -> str:
    text = f'"{v}"' if isinstance(v, str) else repr(v)
    return text if len(text) <= 60 else text[:57] + "..."


class Kind:
    """What a value has to be."""

    def __call__(self, value: Any, path: str) -> Any:
        raise NotImplementedError

    def of(self, unit: str) -> Kind:
        """The same kind for numbers with this unit."""
        return self

    def says(self) -> str:
        """In words."""
        raise NotImplementedError


@dataclass(frozen=True)
class Number(Kind):
    """A number (finite, below 1e100): larger than ``above``, not less than ``least``, smaller than ``below``, at most
    ``most``."""

    above: float | None = None
    least: float | None = None
    below: float | None = None
    most: float | None = None
    whole: bool = False
    unit: str = ""

    def of(self, unit: str) -> Number:
        return replace(self, unit=unit)

    def says(self) -> str:
        limits = [f"{word} {v:g}" for word, v in (("above", self.above), ("from", self.least), ("below", self.below),
                                                  ("up to", self.most)) if v is not None]
        return " ".join(["a whole number" if self.whole else "a number", " and ".join(limits)]).rstrip()

    def __call__(self, value: Any, path: str) -> float | int:
        x = Param("value", 0, int if self.whole else float, unit=self.unit).coerce(value, path)
        ok = abs(x) < LARGEST and (self.above is None or x > self.above) and (self.least is None or x >= self.least) \
            and (self.below is None or x < self.below) and (self.most is None or x <= self.most)
        if not ok:
            raise ConfigError(f"expected {self.says()}, got {_show(value)}", path)
        return x


@dataclass(frozen=True)
class Numbers(Kind):
    """A list of ``n`` numbers (None: one or more; a single number is a list of one). With ``some`` not all are zero."""

    n: int | str | None = None
    item: Number = Number()
    some: bool = False

    def of(self, unit: str) -> Numbers:
        return replace(self, item=self.item.of(unit))

    def says(self) -> str:
        return "a list of numbers" if not isinstance(self.n, int) else f"{self.n} numbers"

    def wrong(self, got: Sequence[Any], n: int | str | None) -> str | None:
        """What is wrong with the length of a list."""
        return None if not isinstance(n, int) or len(got) == n else \
            f"needs {n} number{'s' if n != 1 else ''}, got {len(got)}"

    def __call__(self, value: Any, path: str) -> list[float]:
        items = list(value) if isinstance(value, list | tuple) else [value]
        problem = self.wrong(items, self.n) if items else "is an empty list"
        if problem:
            raise ConfigError(problem, path)
        errors: list[tuple[str, str]] = []
        out = []
        for i, v in enumerate(items):
            try:
                out.append(self.item(v, f"{path}.{i}" if len(items) > 1 else path))
            except ConfigError as e:
                errors += e.errors
        if errors:
            raise ConfigError(errors)
        if self.some and not any(out):
            raise ConfigError("must not be all zero", path)
        return out


@dataclass(frozen=True)
class Rows(Kind):
    """A list of lists of numbers, such as points; at least ``least`` of them, at most ``most``."""

    item: Numbers = Numbers(2)
    least: int = 1
    most: int | None = None

    def of(self, unit: str) -> Rows:
        return replace(self, item=self.item.of(unit))

    def says(self) -> str:
        n = str(self.least) if self.most == self.least else f"{self.least} or more"
        return f"a list of {n} lists with {self.item.says()}"

    def __call__(self, value: Any, path: str) -> list[list[float]]:
        if not isinstance(value, list | tuple) or not self.least <= len(value) <= (self.most or len(value)):
            raise ConfigError(f"expected {self.says()}, got {_show(value)}", path)
        return [self.item(v, f"{path}.{i}") for i, v in enumerate(value)]


@dataclass(frozen=True)
class Word(Kind):
    """One of some words."""

    options: tuple[str, ...]

    def says(self) -> str:
        return " | ".join(self.options)

    def __call__(self, value: Any, path: str) -> str:
        if not isinstance(value, str) or value not in self.options:
            raise ConfigError(f"expected {self.says()}, got {_show(value)}{suggest(str(value), self.options)}", path)
        return value


@dataclass(frozen=True)
class Name(Kind):
    """A text that is not empty (a number becomes its text)."""

    def says(self) -> str:
        return "a name"

    def __call__(self, value: Any, path: str) -> str:
        if value is None or isinstance(value, bool | list | tuple | Mapping) or not str(value):
            raise ConfigError(f"expected {self.says()}, got {_show(value)}", path)
        return str(value)


@dataclass(frozen=True)
class Words(Kind):
    """A list of names (``n`` of them, if given); with ``empty`` they may be the empty text."""

    n: int | None = None
    empty: bool = False

    def says(self) -> str:
        return f"{self.n} names" if self.n else "a list of names"

    def __call__(self, value: Any, path: str) -> list[str]:
        items = list(value) if isinstance(value, list | tuple) else [value]
        if not items or (self.n is not None and len(items) != self.n):
            raise ConfigError(f"expected {self.says()}, got {_show(value)}", path)
        return ["" if self.empty and v in ("", None) else Name()(v, f"{path}.{i}") for i, v in enumerate(items)]


@dataclass(frozen=True)
class Table(Kind):
    """A mapping from names to values of one kind."""

    item: Kind | None = None                     # None: anything
    what: str = "value"

    def of(self, unit: str) -> Table:
        return replace(self, item=None if self.item is None else self.item.of(unit))

    def says(self) -> str:
        return f"a mapping name → {self.what}"

    def __call__(self, value: Any, path: str) -> dict[str, Any]:
        if not isinstance(value, Mapping) or not value:
            raise ConfigError(f"expected {self.says()}, got {_show(value)}", path)
        return {str(k): v if self.item is None else self.item(v, join(path, str(k))) for k, v in value.items()}


@dataclass(frozen=True)
class _Direction(Kind):
    def says(self) -> str:
        return "x, y, z or three numbers"

    def __call__(self, value: Any, path: str) -> str | list[float]:
        if isinstance(value, str) and value in ("x", "y", "z"):
            return value
        if isinstance(value, str) or not isinstance(value, list | tuple):
            raise ConfigError(f"expected {self.says()}, got {_show(value)}", path)
        return Numbers(3, some=True)(value, path)


DIRECTION = _Direction()
"""An axis: ``x``, ``y``, ``z`` or a vector in space."""


def axis_letters(value: Any, path: str) -> str:
    """Components of a displacement: ``all``, or letters such as ``x`` and ``yz`` (also as a list) — a type of
    :class:`Param`."""
    text = "".join(value) if isinstance(value, list | tuple) and all(isinstance(v, str) for v in value) else value
    if text == "all" or (isinstance(text, str) and text and set(text) <= set("xyz") and len(set(text)) == len(text)):
        return str(text)
    raise ConfigError(f"expected all, or letters of x, y, z, got {_show(value)}", path)


def misfits(spec: Mapping[str, Any], table: Mapping[str, Param], dim: int, path: str) -> list[tuple[str, str]]:
    """Problems of an entry that depend on the dimension of the part: lengths of vectors, letters of components."""
    out = []
    for name, p in table.items():
        v = spec.get(name)
        if v is None:
            continue
        if isinstance(p.type, Numbers) and isinstance(p.type.n, str) and isinstance(v, list):
            n = {DIM: dim, TURNS: 1 if dim == 2 else 3, ONE_OR_DIM: 1 if len(v) == 1 else dim}[p.type.n]
            wrong = p.type.wrong(v, n)
            if wrong:
                out.append((join(path, name), wrong))
        elif isinstance(p.type, Rows) and p.type.item.n == DIM and isinstance(v, list):
            out += [(f"{join(path, name)}.{i}", w) for i, r in enumerate(v) if (w := p.type.item.wrong(r, dim))]
        elif p.type is axis_letters and dim == 2 and "z" in str(v):
            out.append((join(path, name), f"a plane part has the directions x and y, got {v}"))
    return out
