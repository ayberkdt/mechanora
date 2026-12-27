"""Fields in configuration files as formulas of the place: ``field: "100 * exp(-z / 20) + 0.5 * r"``.

A formula knows ``x``, ``y``, ``z``, ``r`` (distance from the z axis, in the plane from the origin, and in the section
of a body of revolution from its axis, so ``x``), ``pi``, numbers,
``+ - * / **``, comparisons (1 where true, 0 elsewhere) and the functions of :data:`FUNCTIONS`. Lengths and the value
are in the units of the file. The text is parsed and checked piece by piece; nothing else than these words can run.
"""
from __future__ import annotations

import ast
from collections.abc import Callable
from typing import Any

import numpy as np

from toporlogy.configuration.registry import ConfigError, suggest

__all__ = ["FUNCTIONS", "Formula"]

FUNCTIONS: dict[str, tuple[Callable[..., Any], int]] = {
    "sqrt": (np.sqrt, 1), "exp": (np.exp, 1), "log": (np.log, 1), "sin": (np.sin, 1), "cos": (np.cos, 1),
    "tan": (np.tan, 1), "abs": (np.abs, 1), "atan2": (np.arctan2, 2), "hypot": (np.hypot, 2),
    "min": (np.minimum, 2), "max": (np.maximum, 2),
}
"""Name → function and the number of its arguments."""
_BINARY: dict[type, Callable[[Any, Any], Any]] = {ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply,
                                                  ast.Div: np.divide, ast.Pow: np.power}
_COMPARE: dict[type, Callable[[Any, Any], Any]] = {ast.Lt: np.less, ast.LtE: np.less_equal, ast.Gt: np.greater,
                                                   ast.GtE: np.greater_equal}


class Formula:
    """``Formula("sqrt(x**2 + y**2) + z")(X)`` for points X (n, dim) gives (n,) numbers. A text with other words, or a
    value that is no number at a point, is refused with a message. ``around``: the points lie in the section of a body
    of revolution."""

    def __init__(self, text: str, dim: int = 3, path: str = "field", around: bool = False) -> None:
        self.text, self.path, self.around = str(text), path, bool(around)
        self.names = ("x", "y", "z")[:dim] + ("r", "pi")
        if len(self.text) > 2000:
            raise ConfigError("a formula of more than 2000 characters", path)
        try:
            self._tree = ast.parse(self.text.strip(), mode="eval").body
        except (SyntaxError, ValueError, RecursionError, MemoryError) as e:
            raise ConfigError(f'cannot read the formula "{self.text}": {getattr(e, "msg", e)}', path) from None
        self._value(self._tree, {n: np.full(1, 0.5) for n in self.names})         # every word is looked at once

    def __str__(self) -> str:
        return self.text

    def __repr__(self) -> str:
        return f"Formula({self.text!r})"

    def __call__(self, X: np.ndarray) -> np.ndarray:
        X = np.atleast_2d(np.asarray(X, float))
        known: dict[str, Any] = dict(zip("xyz", X.T, strict=False))
        known.update(r=X[:, 0] if self.around else np.hypot(X[:, 0], X[:, 1]), pi=np.pi)
        with np.errstate(all="ignore"):
            v = np.broadcast_to(np.asarray(self._value(self._tree, known), float), (len(X),))
        bad = ~np.isfinite(v)
        if bad.any():
            at = ", ".join(f"{c:.4g}" for c in X[int(np.argmax(bad))])
            raise ConfigError(f'"{self.text}" is no finite number at ({at})', self.path)
        return np.array(v)

    def _value(self, node: ast.AST, known: dict[str, Any]) -> Any:
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
            return np.float64(node.value)
        if isinstance(node, ast.Name):
            if node.id in known:
                return known[node.id]
            raise ConfigError(f'"{self.text}": unknown name "{node.id}"{suggest(node.id, list(self.names))}; there are '
                              f"{', '.join(self.names)}", self.path)
        with np.errstate(all="ignore"):
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
                v = self._value(node.operand, known)
                return -v if isinstance(node.op, ast.USub) else v
            if isinstance(node, ast.BinOp) and type(node.op) in _BINARY:
                return _BINARY[type(node.op)](self._value(node.left, known), self._value(node.right, known))
            if isinstance(node, ast.Compare) and all(type(op) in _COMPARE for op in node.ops):
                v = [self._value(n, known) for n in (node.left, *node.comparators)]
                hit = [_COMPARE[type(op)](a, b) for op, a, b in zip(node.ops, v[:-1], v[1:], strict=True)]
                return np.prod(np.broadcast_arrays(*hit), axis=0).astype(float)
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
                name = node.func.id
                if name not in FUNCTIONS:
                    raise ConfigError(f'"{self.text}": unknown function "{name}"{suggest(name, list(FUNCTIONS))}; '
                                      f"there are {', '.join(FUNCTIONS)}", self.path)
                f, n = FUNCTIONS[name]
                if len(node.args) != n:
                    raise ConfigError(f'"{self.text}": {name} takes {n} value{"s" if n > 1 else ""}, got '
                                      f"{len(node.args)}", self.path)
                return f(*(self._value(a, known) for a in node.args))
        raise ConfigError(f'"{self.text}": a formula has numbers, {", ".join(self.names)}, + - * / **, < <= > >= and '
                          f"{', '.join(FUNCTIONS)}; nothing else", self.path)
