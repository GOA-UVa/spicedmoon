"""
Lazy loading and unloading of SPICE kernels.

Functions declare their kernel requirements with :func:`needs_kernels`.
Every decorated call opens a :func:`kernel_scope`: nested scopes share state,
missing kernels are loaded once, and all kernels are cleared with
``spice.kclear()`` when the outermost scope exits.
"""
import functools
import inspect
import os
from contextlib import contextmanager
from typing import Dict, Iterable, List, Set

import spiceypy as spice

from spicedmoon import basics, constants

KERNEL_SETS: Dict[str, List[str]] = {
    "base": constants.BASIC_KERNELS,
    "moon": constants.MOON_KERNELS,
}

_depth = 0


def _normalize(path: str) -> str:
    return os.path.normpath(os.path.abspath(path))


def _loaded_paths() -> Set[str]:
    """Return the normalized paths of the kernels currently loaded in SPICE."""
    loaded = set()
    for i in range(spice.ktotal("ALL")):
        file_path = spice.kdata(i, "ALL")[0]
        if file_path:
            loaded.add(_normalize(file_path))
    return loaded


def _resolve_paths(
    kernels_path: str, sets: Iterable[str], extra_paths: Iterable[str]
) -> List[str]:
    paths = []
    for name in sets:
        if name not in KERNEL_SETS:
            raise ValueError(
                f"Unknown kernel set {name!r}; expected one of {sorted(KERNEL_SETS)}"
            )
        paths.extend(
            os.path.join(kernels_path, kernel) for kernel in KERNEL_SETS[name]
        )
    paths.extend(extra_paths)
    return paths


@contextmanager
def kernel_scope(kernels_path: str, *sets: str, extra_paths: Iterable[str] = ()):
    """
    Context manager that ensures the required kernels are loaded.

    Scopes are reentrant: nested scopes only load what is missing and everything
    stays loaded until the outermost scope exits. On exit of the outermost scope
    all kernels are released with ``spice.kclear()``, including any kernels
    loaded before entering the scope.

    Parameters
    ----------
    kernels_path : str
        Directory containing the named kernel sets.
    *sets : str
        Names of the kernel sets to load, e.g. ``"base"`` and ``"moon"``.
    extra_paths : iterable of str
        Additional kernel paths not part of the standard sets.
    """
    global _depth

    if not kernels_path:
        raise ValueError("A valid kernels_path is required")

    _depth += 1
    try:
        loaded_now = _loaded_paths()
        for path in _resolve_paths(kernels_path, sets, extra_paths):
            path = _normalize(path)
            if path not in loaded_now:
                basics.furnsh_safer(path)
                loaded_now.add(path)
        yield
    finally:
        _depth -= 1
        if _depth == 0:
            spice.kclear()


def needs_kernels(*sets: str, path_param: str = "kernels_path"):
    """
    Declare which kernel sets a function requires.

    Kernel loading and cleanup are handled by :func:`kernel_scope`. If the
    wrapped function already accepts ``kernels_path`` (or the argument named by
    ``path_param``), it is read from its signature. Otherwise the wrapper adds
    it as a keyword-only argument, so callers can still pass it without having
    to declare it in the function. Only declare it in the function if the body
    needs to use it (e.g. to load extra kernels).

    Parameters
    ----------
    *sets : str
        Names of the kernel sets required by the function.
    path_param : str
        Name of the argument holding the kernels directory.
    """
    unknown = [name for name in sets if name not in KERNEL_SETS]
    if unknown:
        raise ValueError(
            f"Unknown kernel sets {unknown}; expected names from {sorted(KERNEL_SETS)}"
        )

    def decorator(func):
        signature = inspect.signature(func)
        takes_path = path_param in signature.parameters
        public_signature = (
            signature
            if takes_path
            else signature.replace(
                parameters=[
                    *signature.parameters.values(),
                    inspect.Parameter(path_param, inspect.Parameter.KEYWORD_ONLY),
                ]
            )
        )

        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            bound = public_signature.bind(*args, **kwargs)
            bound.apply_defaults()
            kernels_path = bound.arguments[path_param]
            if not takes_path:
                kwargs = dict(kwargs)
                kwargs.pop(path_param, None)
            with kernel_scope(kernels_path, *sets):
                return func(*args, **kwargs)

        wrapper.__signature__ = public_signature
        return wrapper

    return decorator


needs_base_kernels = needs_kernels("base")
needs_all_kernels = needs_kernels("base", "moon")
