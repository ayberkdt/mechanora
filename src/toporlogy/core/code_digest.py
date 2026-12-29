"""Which code a function runs: digests of its own code and of every module that it can reach
(``docs/foundations/prereg/GP_G14a_thread.md``).

    code_of(function)      # {"toporlogy.cad.files": "3f…", "numpy": "numpy 2.3.1", "code of f": "a1…", "value E":
    "9c…"}

A stored result is out of date when the code that made it has changed. The modules are found in the text of the source
files from the module of the function on: imports, also inside of functions and by ``import_module("name")``, and files
beside a module that its text names, such as a worker that runs in a process of its own or a table of data. Modules of
an installed package count by the version of the package, all others by a digest of their text.

For a function of a script or a notebook its compiled code counts (another comment changes nothing), the functions and
classes of the script that it names, and the plain values that it takes from there or from around it, as they are now.
A value that has no digest is an error: a constant that nobody sees is how old results come back.

What cannot be seen: modules whose name is put together at run time, programs outside of Python, the environment, the
clock, random numbers without a seed, and files that a function opens by itself. A package's ``__init__`` counts only
where a name is taken from the package itself. A source file that was edited after this process had started counts with
the number of the process, since nobody can say which text it runs.
"""
from __future__ import annotations

import ast
import dis
import functools
import importlib.util
import inspect
import os
import sys
import sysconfig
import time
import types
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

from toporlogy.core.digest import digest, file_digest

__all__ = ["HiddenInput", "code_of", "modules_reached"]

_HOME = Path(__file__).resolve().parents[1]
_START = time.time() - 2.0                                 # clocks of file systems are coarse: on the safe side
_OUTSIDE = tuple({Path(sysconfig.get_paths()[k]).resolve() for k in ("stdlib", "platstdlib", "purelib", "platlib")})


class HiddenInput(TypeError):
    """A function depends on a value that cannot be written down."""


def _own(origin: str | None) -> Path | None:
    """The source file if it is ours or the user's, None for installed packages and compiled modules."""
    if origin is None or not origin.endswith(".py"):
        return None
    p = Path(origin).resolve()
    if p.is_relative_to(_HOME):
        return p
    installed = {"site-packages", "dist-packages"} & {*p.parts, *Path(origin).parts}               # also behind links
    return None if installed or any(p.is_relative_to(q) for q in _OUTSIDE) else p


@functools.cache
def _origin(name: str) -> str | None:
    """Where a module comes from; "" if there is none of that name."""
    m = sys.modules.get(name)
    at = getattr(m, "__file__", None)
    if at:
        return str(at)
    try:
        s = importlib.util.find_spec(name)
    except (ImportError, ValueError, AttributeError):
        return ""
    return "" if s is None else s.origin


def _imports(tree: ast.AST, name: str, package: bool) -> set[str]:
    """Names of modules in the import statements of a text. A name taken out of a package counts as a module if there
    is one, as the package itself if not."""
    out: set[str] = set()

    def visit(node: ast.AST) -> None:
        if isinstance(node, ast.If) and "TYPE_CHECKING" in ast.dump(node.test):
            for other in node.orelse:
                visit(other)
            return
        if isinstance(node, ast.Import):
            out.update(a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom):
            base = node.module or ""
            if node.level:
                up = name.split(".") if package else name.split(".")[:-1]
                up = up[:len(up) - node.level + 1]
                base = ".".join([*up, *([node.module] if node.module else [])])
            for a in node.names:
                sub = f"{base}.{a.name}"
                out.add(sub if _origin(sub) not in ("", None) and _own(_origin(base) or None) else base)
        elif isinstance(node, ast.Call):
            f, first = node.func, node.args[0] if node.args else None
            called = f.attr if isinstance(f, ast.Attribute) else f.id if isinstance(f, ast.Name) else ""
            if called in ("import_module", "find_spec", "__import__") and isinstance(first, ast.Constant) \
                    and isinstance(first.value, str):
                out.add(first.value)
        for n in ast.iter_child_nodes(node):
            visit(n)
    visit(tree)
    return out


def _beside(tree: ast.AST, folder: Path) -> set[Path]:
    """Files in the folder of a module that its text names."""
    said = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)
            and 3 < len(n.value) < 80 and "." in n.value and not set(n.value) & set("\n*?<>:")}
    return {folder / w for w in said if (folder / w).is_file()}


@functools.cache
def _look(name: str) -> tuple[str, frozenset[str], tuple[tuple[str, str], ...]] | None:
    """Digest of the text of a module of ours, what it imports, and the files beside it that it names; None for the
    others. Read once: a process runs what it has loaded, not what a file says later."""
    p = _own(_origin(name) or None)
    if p is None:
        return None
    text = p.read_text(encoding="utf-8")
    tree, package = ast.parse(text), p.name == "__init__.py"
    found, inside = _imports(tree, name, package), name if package else name.rpartition(".")[0]
    data = []
    for q in sorted(_beside(tree, p.parent)):
        if q.suffix == ".py":
            found.add(f"{inside}.{q.stem}" if inside else q.stem)
        else:
            data.append((f"{inside}/{q.name}", file_digest(q)))
    late = f" edited while process {os.getpid()} of {_START:.0f} ran" if p.stat().st_mtime > _START else ""
    return digest(text) + late, frozenset(found - {name}), tuple(data)


def modules_reached(*names: str) -> dict[str, str]:
    """{module of ours: digest of its text, package of others: version} from these modules on."""
    out: dict[str, str] = {}
    todo = list(names)
    while todo:
        n = todo.pop()
        if n in out or not n:
            continue
        look = _look(n)
        if look is None:
            top = n.split(".")[0]
            if top not in sys.stdlib_module_names and _origin(n) != "":
                out[top] = _version(top)
            continue
        out[n] = look[0]
        out.update(look[2])
        todo += look[1]
    return out


@functools.cache
def _version(top: str) -> str:
    from importlib.metadata import PackageNotFoundError, packages_distributions, version
    for d in (*packages_distributions().get(top, ()), top):
        try:
            return f"{d} {version(d)}"
        except PackageNotFoundError:
            continue
    return "version unknown"


def _codes(code: types.CodeType) -> list[types.CodeType]:
    """A piece of compiled code and those inside of it."""
    return [code, *(q for c in code.co_consts if isinstance(c, types.CodeType) for q in _codes(c))]


def _compiled(code: types.CodeType) -> str:
    """Digest of what a function does, without its lines and comments. The kinds of its constants count."""
    return digest([[c.co_code, list(c.co_names), list(c.co_varnames), list(c.co_freevars), c.co_argcount,
                    [f"{type(v).__name__} {v!r}" for v in c.co_consts if not isinstance(v, types.CodeType)]]
                   for c in _codes(code)])


def _taken(code: types.CodeType) -> set[str]:
    """Modules that a piece of compiled code imports by itself."""
    out: set[str] = set()
    for c in _codes(code):
        base = ""
        for i in dis.get_instructions(c):
            if i.opname == "IMPORT_NAME":
                base = str(i.argval)
                out.add(base)
            elif i.opname == "IMPORT_FROM" and _origin(f"{base}.{i.argval}") not in ("", None):
                out.add(f"{base}.{i.argval}")
        if {"import_module", "__import__"} & set(c.co_names):
            out |= {v for v in c.co_consts if isinstance(v, str) and v.replace(".", "").isidentifier() and _origin(v)}
    return out


_FUNCTIONS = (types.FunctionType, type, types.BuiltinFunctionType, functools.partial, functools._lru_cache_wrapper)


def code_of(function: Callable[..., Any], write: Callable[[Any], str] = digest) -> dict[str, str]:
    """Everything that decides what ``function`` does apart from its arguments, as a table of short texts. ``write``:
    from a value to its digest."""
    out: dict[str, str] = {"python": ".".join(map(str, sys.version_info[:3]))}
    seen: set[int] = set()

    def value(name: str, v: Any) -> None:
        if isinstance(v, list | tuple | dict) and _holds_functions(v):
            for k, q in v.items() if isinstance(v, dict) else enumerate(v):
                thing(f"{name}[{k}]", q)
            return
        try:
            out[_free(name)] = write(v)
        except (TypeError, ValueError) as e:
            raise HiddenInput(f"{name} is used and has no digest ({e}); hand it over as an input") from None

    def _free(name: str) -> str:
        n, k = name, 2
        while n in out:
            n, k = f"{name} ({k})", k + 1
        return n

    def one(f: Any, at: str) -> None:
        if isinstance(f, functools.partial):
            value(f"arguments of {at}", [list(f.args), dict(f.keywords)])
            one(f.func, at)
            return
        f = inspect.unwrap(f) if callable(f) else f
        if id(f) in seen:
            return
        seen.add(id(f))
        if not isinstance(f, types.FunctionType | type):
            m = getattr(f, "__module__", None)
            if not isinstance(f, _FUNCTIONS) or not m:
                raise HiddenInput(f"{at}: a function is needed, got {type(f).__name__}")
            out.update(modules_reached(m))
            return
        if _in_a_module(f, f.__module__):
            out.update(modules_reached(f.__module__))
            return
        if isinstance(f, type):                                                                  # a class of a script
            for base in f.__mro__[1:]:
                if base is not object:
                    one(base, base.__name__)
            for k, v in vars(f).items():
                v = v.__func__ if isinstance(v, staticmethod | classmethod) else v
                for g in (v.fget, v.fset) if isinstance(v, property) else (v,):
                    if isinstance(g, types.FunctionType):
                        script(g, f"{f.__name__}.{k}")
                    elif g is not None and not k.startswith("_") and not hasattr(g, "__get__"):
                        value(f"value {f.__name__}.{k}", g)
            return
        script(f, at)

    def script(f: types.FunctionType, at: str) -> None:
        """A function of a script, a test or a notebook: its code and what it names there."""
        out[_free(f"code of {at}")] = _compiled(f.__code__)
        out.update(modules_reached(*_taken(f.__code__)))
        around = dict(zip(f.__code__.co_freevars, (_cell(c) for c in f.__closure__ or ()), strict=False))
        around |= {f"default {i} of {at}": v for i, v in enumerate(f.__defaults__ or ())}
        around |= {f"default {k} of {at}": v for k, v in (f.__kwdefaults__ or {}).items()}
        names = {n for c in _codes(f.__code__) for n in c.co_names}
        around |= {n: f.__globals__[n] for n in sorted(names) if n in f.__globals__ and n not in around}
        for n, v in around.items():
            thing(n, v)

    def thing(n: str, v: Any) -> None:
        if isinstance(v, types.ModuleType):
            out.update(modules_reached(v.__name__))
        elif isinstance(v, _FUNCTIONS):
            one(v, n)
        else:
            value(n if n.startswith("value ") else f"value {n}", v)
    one(function, getattr(function, "__name__", "the function"))
    return dict(sorted(out.items()))


def _holds_functions(v: Any) -> bool:
    inside = v.values() if isinstance(v, dict) else v if isinstance(v, list | tuple) else ()
    return isinstance(v, _FUNCTIONS) or any(_holds_functions(q) for q in inside)


def _cell(c: Any) -> Any:
    try:
        return c.cell_contents
    except ValueError:                                                                         # not bound yet
        return None


def _in_a_module(f: Any, module: str | None) -> bool:
    """Whether ``f`` is a function of an importable module at its top, so that the text of the module says it all."""
    if not module or module == "__main__":
        return False
    m = sys.modules.get(module)
    at = getattr(m, "__file__", None)
    if m is None or not at:
        return False
    if _own(at) is None:
        return True                                                                      # of an installed package
    v: Any = m
    for part in f.__qualname__.split("."):
        v = getattr(v, part, None)
    return (v is f or inspect.unwrap(v) is f if callable(v) else False) and Path(at).resolve().is_relative_to(_HOME)


def changed(old: Mapping[str, str], new: Mapping[str, str]) -> list[str]:
    """What is different between two answers of :func:`code_of`."""
    return [k for k in sorted({*old, *new}) if old.get(k) != new.get(k)]
