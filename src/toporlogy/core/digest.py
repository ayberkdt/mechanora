"""One short name for a table of numbers: the same content has the same digest on every platform and in every version.

>>> digest({"E": 210e3, "points": [[0, 0], [1, 0]]}) == digest({"points": [[0.0, 0.0], [1.0, 0.0]], "E": 210000})
True

A result that carries the digest of its model can be traced to it, and a stored factorisation or a stored state can say
that it belongs to another model. What counts is the value, not how it is held: whole numbers and floats of the same
value are the same, a list of numbers and an array too, −0 is 0, the order of the keys of a table does not matter. One
unit in the last place of one number gives another digest. A NaN is refused (it is not equal to itself), and so is a
function: what it returns at given points has a digest, the function has none.

The digest is the SHA-256 of a byte string that is written out here and does not depend on ``pickle``, ``repr`` or a
version of NumPy: every value is a letter for its kind, its size, and its content, numbers as little-endian IEEE 754
double precision. Digests are for telling models apart, not for security.
"""
from __future__ import annotations

import hashlib
from collections.abc import Mapping, Sequence
from dataclasses import fields, is_dataclass
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp

__all__ = ["digest", "file_digest"]

_WHOLE = 2 ** 53                                                        # whole numbers that a double holds exactly


def digest(*parts: Any, length: int = 16) -> str:
    """The first ``length`` hexadecimal digits (4 to 64) of the digest of ``parts`` (module notes)."""
    if not 4 <= int(length) <= 64:
        raise ValueError(f"length: 4 to 64 digits, got {length!r}")
    h = hashlib.sha256()
    for p in parts:
        _feed(h, p, "the content")
    return h.hexdigest()[:int(length)]


def file_digest(path: str | Path, length: int = 16) -> str:
    """The same of the bytes of a file: what ``sha256sum`` prints, shortened."""
    if not 4 <= int(length) <= 64:
        raise ValueError(f"length: 4 to 64 digits, got {length!r}")
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()[:int(length)]


def _text(h: Any, kind: bytes, s: str) -> None:
    b = s.encode("utf-8")
    h.update(kind + str(len(b)).encode() + b":" + b)


def _numbers(h: Any, a: np.ndarray, at: str) -> None:
    if a.dtype.kind in "iub":
        if a.dtype.kind != "b" and a.size and (int(a.max()) > _WHOLE or int(a.min()) < -_WHOLE):
            raise ValueError(f"{at}: a whole number beyond 2^53 has no exact place in a digest")
        v = a.astype("<f8")
    else:
        v = np.array(a, dtype="<c16" if a.dtype.kind == "c" else "<f8")
        if np.isnan(v).any():
            raise ValueError(f"{at}: not a number")
    if not v.size:                                                                              # [] and an empty array
        h.update(b"L0:")
        return
    v = v + 0.0                                                                                          # −0 becomes 0
    kind = b"C" if v.dtype.kind == "c" else b"F"
    h.update(kind + ",".join(map(str, v.shape)).encode() + b":")
    h.update(np.ascontiguousarray(v).tobytes())


def _feed(h: Any, x: Any, at: str) -> None:
    if x is None:
        h.update(b"N;")
    elif isinstance(x, str):
        _text(h, b"S", x)
    elif isinstance(x, bytes):
        h.update(b"B" + str(len(x)).encode() + b":" + x)
    elif sp.issparse(x):
        A = sp.csr_matrix(x, copy=True)
        A.sum_duplicates()
        A.eliminate_zeros()
        A.sort_indices()
        h.update(b"M")
        for v in (np.array(A.shape), A.indptr, A.indices, A.data):
            _numbers(h, np.asarray(v), at)
    elif isinstance(x, bool | int | float | complex | np.number | np.bool_ | np.ndarray):
        a = np.asarray(x)
        if a.dtype.kind in "iubfc":
            _numbers(h, a, at)
        elif a.dtype.kind in "US":
            _feed(h, [str(v) for v in a.ravel().tolist()] + list(a.shape), at)
        else:
            raise TypeError(f"{at}: an array of {a.dtype} has no digest")
    elif isinstance(x, Mapping):
        keys = sorted(x, key=str)
        if len({str(k) for k in keys}) < len(keys):
            raise ValueError(f"{at}: two keys of a table with the same text")
        h.update(b"T" + str(len(keys)).encode() + b":")
        for k in keys:
            _text(h, b"K", str(k))
            _feed(h, x[k], f"{at}, {k}")
    elif isinstance(x, set | frozenset):
        _feed(h, sorted(x, key=str), at)
    elif isinstance(x, Sequence):
        plain = _plain(x)
        if plain is not None:
            _numbers(h, plain, at)
            return
        h.update(b"L" + str(len(x)).encode() + b":")
        for i, v in enumerate(x):
            _feed(h, v, f"{at}, {i}")
    elif is_dataclass(x) and not isinstance(x, type):
        _text(h, b"D", type(x).__name__)
        _feed(h, {f.name: getattr(x, f.name) for f in fields(x)}, at)
    else:
        what = "a function" if callable(x) else type(x).__name__
        raise TypeError(f"{at}: {what} has no digest; give the numbers that it stands for")


def _plain(x: Sequence[Any]) -> np.ndarray | None:
    """A nested list of numbers as an array, None for anything else."""
    if not len(x):
        return None
    try:
        a = np.asarray(x)
    except ValueError:                                                                  # rows of different lengths
        return None
    return a if a.dtype.kind in "iubfc" else None
