"""A preregistration written from SB6 on gives the reason of every numerical limit (WP16-T5, docs/foundations/TOLERANCES.md).

The older files are listed in ``docs/foundations/prereg/before_the_rule.txt`` and stay as they are."""
from __future__ import annotations

import re
from pathlib import Path

PREREG = Path(__file__).resolve().parents[2] / "docs" / "foundations" / "prereg"
LIMIT = re.compile(r"limit|threshold|tolerance|eşik", re.IGNORECASE)
REASON = re.compile(r"reason|dayanağı|gerekçe", re.IGNORECASE)


def _cells(line: str) -> list[str]:
    return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]


def unexplained(text: str) -> list[str]:
    """Rows of check tables whose limit holds a number and whose reason is missing; also tables without the column."""
    out, lines, i = [], text.split("\n"), 0
    while i < len(lines):
        if not lines[i].startswith("|") or i + 1 == len(lines) or not re.fullmatch(r"\|[-:| ]+\|", lines[i + 1].strip()):
            i += 1
            continue
        head = _cells(lines[i])
        limit = next((k for k, c in enumerate(head) if LIMIT.search(c) and not REASON.search(c)), None)
        reason = next((k for k, c in enumerate(head) if REASON.search(c)), None)
        i += 2
        while i < len(lines) and lines[i].startswith("|"):
            row = _cells(lines[i])
            if limit is not None and limit < len(row) and re.search(r"\d", row[limit]):
                why = row[reason] if reason is not None and reason < len(row) else ""
                if len(why) < 8:
                    out.append(f"{row[0]}: limit {row[limit]!r}, reason {why!r}")
            i += 1
    return out


def test_every_new_limit_has_a_reason() -> None:
    old = (PREREG / "before_the_rule.txt").read_text(encoding="utf-8").split()
    assert len(old) == 112 and all((PREREG / f"{n}.md").is_file() for n in old), "the list is closed"
    new = sorted(p for p in PREREG.glob("*.md") if p.stem not in old)
    assert "SB6_traceability" in {p.stem for p in new}
    bad = {p.name: unexplained(p.read_text(encoding="utf-8")) for p in new}
    assert not {k: v for k, v in bad.items() if v}


def test_the_rule_sees_a_missing_reason() -> None:
    head = "| ID | Check | Limit | Reason for the limit |\n|---|---|---|---|\n"
    assert unexplained(head + "| A | a | 1e-9 | rounding of 1e3 terms |\n| B | b | none | — |\n") == []
    assert len(unexplained(head + "| A | a | 1e-9 | — |\n| B | b | 5 % | ok |\n")) == 2
    assert len(unexplained("| ID | Threshold |\n|---|---|\n| A | 1e-9 |\n")) == 1
    assert unexplained("| ID | Measured |\n|---|---|\n| A | 1e-9 |\n") == []
