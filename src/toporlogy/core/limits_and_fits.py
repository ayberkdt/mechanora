"""Tolerances and preferred sizes of drawings, in millimetres (``docs/foundations/prereg/GP_G12a_tolerances.md``).

    grade_width(30.0, 7)                      # 0.021: the width of IT7 for a size of 30 mm
    deviations(30.0, "H7")                    # (0.0, 0.021)
    next_size(7.3, DRILLS)                    # 7.3 → 7.4, the next drill that there is in the list

The widths of the grades are those of the table of ISO 286-1, written down from memory and held to the formula behind
it, i = 0.45 D^(1/3) + 0.001 D micrometres with D the geometric mean of the ends of a range of sizes; the table rounds.
Of the positions of the tolerance zones only those without a deviation of their own are here: H (0 to +), h (− to 0)
and js (half to each side). Others, such as g6 or p6, have to be given as numbers.
"""
from __future__ import annotations

import bisect
import math
from collections.abc import Sequence

from toporlogy.references import cite

__all__ = ["DRILLS", "GRADES", "RANGES", "SHEETS", "deviations", "grade_formula", "grade_width", "next_size"]

RANGES = (3.0, 6.0, 10.0, 18.0, 30.0, 50.0, 80.0, 120.0, 180.0, 250.0)
"""Upper ends of the ranges of sizes; the first one starts at 1."""
GRADES = {
    5: (4, 5, 6, 8, 9, 11, 13, 15, 18, 20), 6: (6, 8, 9, 11, 13, 16, 19, 22, 25, 29),
    7: (10, 12, 15, 18, 21, 25, 30, 35, 40, 46), 8: (14, 18, 22, 27, 33, 39, 46, 54, 63, 72),
    9: (25, 30, 36, 43, 52, 62, 74, 87, 100, 115), 10: (40, 48, 58, 70, 84, 100, 120, 140, 160, 185),
    11: (60, 75, 90, 110, 130, 160, 190, 220, 250, 290), 12: (100, 120, 150, 180, 210, 250, 300, 350, 400, 460),
    13: (140, 180, 220, 270, 330, 390, 460, 540, 630, 720), 14: (250, 300, 360, 430, 520, 620, 740, 870, 1000, 1150)}
"""Widths in micrometres for each range [iso_286_1]."""
_TIMES = {5: 7, 6: 10, 7: 16, 8: 25, 9: 40, 10: 64, 11: 100, 12: 160, 13: 250, 14: 400}

DRILLS = tuple([round(1.0 + 0.1 * k, 1) for k in range(131)] + [14.5 + 0.5 * k for k in range(36)]
               + [33.0 + k for k in range(18)])
"""Twist drills: every tenth up to 14, every half up to 32, every whole one up to 50. A shop has its own list."""
SHEETS = (0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0)
"""Common thicknesses of sheets and plates."""


def _range(size: float) -> int:
    if not 0.0 < size <= RANGES[-1]:
        raise ValueError(f"a size above 0 and up to {RANGES[-1]:g} mm, got {size!r}")
    return bisect.bisect_left(RANGES, size)


@cite("iso_286_1", note="widths of the grades IT5 to IT14, from memory")
def grade_width(size: float, grade: int) -> float:
    """Width of the tolerance zone of a grade (5 to 14) for a nominal size, in mm."""
    if grade not in GRADES:
        raise ValueError(f"grade: 5 to 14, got {grade!r}")
    return GRADES[grade][_range(size)] * 1e-3


def grade_formula(size: float, grade: int) -> float:
    """The width before the table rounds it, in mm."""
    k = _range(size)
    D = math.sqrt((RANGES[k - 1] if k else 1.0) * RANGES[k])
    return _TIMES[grade] * (0.45 * D ** (1.0 / 3.0) + 0.001 * D) * 1e-3


def deviations(size: float, zone: str) -> tuple[float, float]:
    """Lower and upper deviation in mm of a zone such as "H7", "h6" or "js9"."""
    letter = zone.rstrip("0123456789")
    if letter not in ("H", "h", "js", "JS") or not zone[len(letter):]:
        raise ValueError(f"zone: H, h or js with a grade, got {zone!r}; give other zones as two numbers")
    w = grade_width(size, int(zone[len(letter):]))
    return (0.0, w) if letter == "H" else (-w, 0.0) if letter == "h" else (-0.5 * w, 0.5 * w)


def next_size(value: float, sizes: Sequence[float], up: bool = True) -> float:
    """The next size in a list, at or above the value, or at or below it."""
    s = sorted(sizes)
    i = bisect.bisect_left(s, value - 1e-9) if up else bisect.bisect_right(s, value + 1e-9) - 1
    if not 0 <= i < len(s):
        raise ValueError(f"no size {'above' if up else 'below'} {value:g} in the list from {s[0]:g} to {s[-1]:g}")
    return float(s[i])
