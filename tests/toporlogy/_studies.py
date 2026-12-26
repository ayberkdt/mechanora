"""The raw numbers behind a verdict, for YKN: while ``ykn test`` records, they go into the record and its audit judges
them again. In an ordinary run, or without YKN, nothing happens."""
from __future__ import annotations

try:
    from ykn.evidence.pytest_plugin import observe_order, observe_study
except ImportError:
    def observe_order(levels, formal_order, tolerance):
        """(size, error) of a series of meshes, the order of the theory and how far the measured one may be from it."""

    def observe_study(kind, **numbers):
        """Any other kind of study."""
