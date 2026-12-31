"""What of a file was understood (``docs/foundations/prereg/GP_G9b_input_files.md``).

Every keyword or card that occurs in a file has at least one line in its :class:`Compatibility`, with one of five
words:

* ``supported``: the model says the same as the file;
* ``approximate``: it is taken in, with a difference that the line names;
* ``unsupported``: known, but this library does not take it in: the model is not that of the file;
* ``unknown``: a word that the reader has never heard of;
* ``decision``: only the user can say what is meant, such as the units of the numbers.

Nothing is left out without a word. A model with lines of the last three kinds is not calculated until the user has
accepted them by name (:func:`toporlogy.exchange.solving.structure_of`).
"""
from __future__ import annotations

import json
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, field
from pathlib import Path

__all__ = ["LEVELS", "Compatibility", "WordFinding"]

LEVELS = ("supported", "approximate", "unsupported", "unknown", "decision")


@dataclass(frozen=True)
class WordFinding:
    """``word``: keyword, card or option; ``level``: one of :data:`LEVELS`; ``why``: what is different or missing;
    ``lines``: where in the file (the first few); ``times``: how often."""

    word: str
    level: str
    why: str = ""
    lines: tuple[int, ...] = ()
    times: int = 1

    def __post_init__(self) -> None:
        if self.level not in LEVELS:
            raise ValueError(f"level: {' | '.join(LEVELS)}, got {self.level!r}")
        if self.level != "supported" and not self.why:
            raise ValueError(f"{self.word}: say why it is {self.level}")

    def __str__(self) -> str:
        at = f" (line {', '.join(map(str, self.lines))}{', …' if self.times > len(self.lines) else ''})" if \
            self.lines else ""
        return f"{self.level}: {self.word}{at}" + (f": {self.why}" if self.why else "")


@dataclass
class Compatibility:
    """The findings of one file, one for every word, level and reason."""

    file: str = ""
    program: str = ""
    findings: list[WordFinding] = field(default_factory=list)

    def add(self, word: str, level: str, why: str = "", line: int | None = None, times: int = 1) -> None:
        at = () if line is None else (int(line),)
        for i, f in enumerate(self.findings):
            if (f.word, f.level, f.why) == (word, level, why):
                self.findings[i] = WordFinding(word, level, why, (f.lines + at)[:5], f.times + times)
                return
        self.findings.append(WordFinding(word, level, why, at, times))

    def of(self, *levels: str) -> list[WordFinding]:
        return [f for f in self.findings if f.level in levels]

    def __iter__(self) -> Iterator[WordFinding]:
        return iter(sorted(self.findings, key=lambda f: (-LEVELS.index(f.level), f.word)))

    @property
    def worst(self) -> str:
        """The level of the file: the last of :data:`LEVELS` that occurs, units aside."""
        seen = {f.level for f in self.findings if f.word != "units"}
        return next((v for v in ("unknown", "unsupported", "decision", "approximate") if v in seen), "supported")

    def words(self) -> set[str]:
        return {f.word for f in self.findings}

    def lines(self) -> list[str]:
        n = {v: len(self.of(v)) for v in LEVELS}
        return [f"{self.file or 'model'} ({self.program}): " + ", ".join(f"{k} {v}" for v, k in n.items() if k),
                *(str(f) for f in self)]

    def merged(self, others: Iterable[Compatibility]) -> Compatibility:
        out = Compatibility(self.file, self.program, list(self.findings))
        for o in others:
            for f in o.findings:
                for line in f.lines or (None,):
                    out.add(f.word, f.level, f.why, line, 1 if f.lines else f.times)
        return out

    def to_dict(self) -> dict[str, object]:
        return {"file": self.file, "program": self.program, "worst": self.worst,
                "findings": [{**asdict(f), "lines": list(f.lines)} for f in self]}

    def save(self, path: str | Path) -> Path:
        p = Path(path)
        p.write_text(json.dumps(self.to_dict(), ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        return p
