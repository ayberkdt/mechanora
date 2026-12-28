"""Assemblies: parts that are drawn once and stand in one or many places.

A :class:`CadAssembly` holds its parts by name and a tree of :class:`CadNode`. A node has a place relative to the node
above it; a leaf names a part. The same part in ten places is one entry of ``parts`` and ten leaves, so that measures,
meshes and reduced models are made once. A file with a single part is an assembly with one leaf."""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from toporlogy.cad.model import CadPart, placement, placement_error
from toporlogy.core.mass_properties import MassDistribution

__all__ = ["CadAssembly", "CadInstance", "CadNode", "assembled"]


@dataclass(frozen=True, eq=False)
class CadNode:
    """``name``: of this place, as the file has it; ``place``: 4 × 4, relative to the node above; ``part``: the key of a
    part for a leaf, nothing for a group."""

    name: str
    place: np.ndarray = field(default_factory=lambda: np.eye(4))
    part: str | None = None
    children: tuple[CadNode, ...] = ()
    colour: tuple[float, float, float] | None = None

    def __post_init__(self) -> None:
        if placement_error(self.place) > 1e-9:
            raise ValueError(f"{self.name}: the place must be a rigid motion")
        if (self.part is None) == (not self.children):
            raise ValueError(f"{self.name}: a node has a part or children")


@dataclass(frozen=True, eq=False)
class CadInstance:
    """A part in its place. ``path``: the names from the top, joined by "/", made different where the file repeats
    one."""

    path: str
    part: str
    place: np.ndarray
    colour: tuple[float, float, float] | None = None


@dataclass(frozen=True, eq=False)
class CadAssembly:
    """``parts``: each drawn once; ``root``: the tree; ``source``: what is known of the file
    (:mod:`toporlogy.cad.files`)."""

    parts: Mapping[str, CadPart]
    root: CadNode
    source: Any = None

    def __post_init__(self) -> None:
        used = {i.part for i in self.instances}
        if used - set(self.parts):
            raise ValueError(f"no such parts: {sorted(used - set(self.parts))}")

    @property
    def name(self) -> str:
        return self.root.name

    @property
    def instances(self) -> tuple[CadInstance, ...]:
        """Every leaf with its place in the whole, in the order of the tree."""
        out: list[CadInstance] = []

        def walk(n: CadNode, above: np.ndarray, path: str, colour: Any) -> None:
            T, own = above @ n.place, n.colour or colour
            if n.part is not None:
                out.append(CadInstance(path, n.part, T, own))
            count: Counter[str] = Counter()
            for c in n.children:
                count[c.name] += 1
                again = f"{c.name}({count[c.name]})" if count[c.name] > 1 else c.name
                walk(c, T, f"{path}/{again}", own)
        walk(self.root, np.eye(4), self.root.name, None)
        return tuple(out)

    @property
    def levels(self) -> int:
        """How deep the tree is: 1 for a single part, 2 for parts under one name."""
        def deep(n: CadNode) -> int:
            return 1 + max(map(deep, n.children), default=0)
        return deep(self.root)

    @property
    def used(self) -> dict[str, int]:
        """How often each part stands in the assembly."""
        return dict(Counter(i.part for i in self.instances))

    def instance(self, path: str) -> CadInstance:
        found = [i for i in self.instances if i.path == path]
        if not found:
            raise KeyError(f"no part at {path!r}; there are {', '.join(i.path for i in self.instances)}")
        return found[0]

    def placed(self, path: str) -> CadPart:
        """The part at ``path`` in the coordinates of the whole."""
        i = self.instance(path)
        p = self.parts[i.part].moved(i.place)
        return replace(p, name=path, colour=i.colour or p.colour)

    def one(self) -> CadPart:
        """The part of an assembly that has only one, in the coordinates of the whole."""
        if len(self.instances) != 1:
            there = ", ".join(i.path for i in self.instances)
            raise ValueError(f"{self.name} has {len(self.instances)} parts: {there}")
        i = self.instances[0]
        p = self.parts[i.part]
        return p if np.array_equal(i.place, np.eye(4)) else p.moved(i.place)

    def mass(self, density: float | Mapping[str, float] = 1.0) -> MassDistribution:
        """Mass, centre and second moments of everything; ``density`` (mass per mm³) for all parts or by part."""
        total: MassDistribution | None = None
        own: dict[str, MassDistribution] = {}
        for i in self.instances:
            if i.part not in own:
                if not isinstance(density, (int, float)) and i.part not in density:
                    raise KeyError(f"no density for {i.part!r}")
                d = density if isinstance(density, (int, float)) else density[i.part]
                own[i.part] = self.parts[i.part].mass(d)
            m = own[i.part].moved(i.place[:3, :3], i.place[:3, 3])
            total = m if total is None else total + m
        assert total is not None
        return total

    def box(self) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
        for i in self.instances:
            a, b = (self.parts[i.part].box if np.array_equal(i.place[:3, :3], np.eye(3))
                    else self.parts[i.part].moved(_turn(i.place)).box)
            lo, hi = np.minimum(lo, a + i.place[:3, 3]), np.maximum(hi, b + i.place[:3, 3])
        return lo, hi

    def tree(self) -> Iterator[str]:
        """The tree as lines of text."""
        def walk(n: CadNode, depth: int) -> Iterator[str]:
            yield "  " * depth + n.name + (f"  [{n.part}]" if n.part is not None else "")
            for c in n.children:
                yield from walk(c, depth + 1)
        yield from walk(self.root, 0)


def _turn(T: np.ndarray) -> np.ndarray:
    return placement(T[:3, :3])


def assembled(name: str, parts: Mapping[str, tuple[CadPart, Any]]) -> CadAssembly:
    """Parts with their places (4 × 4) under one name. The same :class:`CadPart` in several places is one part."""
    own: dict[str, CadPart] = {}
    leaves = []
    for k, (p, T) in parts.items():
        key = next((q for q, o in own.items() if o is p), None)
        if key is None:
            key = p.name if p.name not in own else f"{p.name}({sum(q.startswith(p.name) for q in own) + 1})"
            own[key] = p
        leaves.append(CadNode(k, np.asarray(T, float), key))
    return CadAssembly(own, CadNode(name, children=tuple(leaves)))
