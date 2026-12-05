"""Check the programs and Python modules needed by a pipeline."""

import shutil
from collections.abc import Iterable, Mapping
from importlib import import_module


def check_deps(binaries: Iterable[str] = (), modules: Iterable[str] = ()) -> bool:
    """Report each missing dependency and return whether all are available.

    Args:
        binaries: Program names looked up in ``PATH``.
        modules: Python modules that must be importable.

    Returns:
        ``True`` when every program and module is available. Each missing
        item is printed to standard output.
    """
    available = True
    for binary in binaries or ():
        if shutil.which(binary) is None:
            print(f"Error: {binary} not found.")
            available = False
    for module in modules or ():
        try:
            import_module(module)
        except ImportError:
            print(f"Error: could not import {module} module.")
            available = False
    return available


def check_dependencies(dep_struct: Mapping[str, Iterable[str]] | None = None) -> bool:
    """Check dependencies given in the historical mapping format.

    Args:
        dep_struct: Mapping with optional ``"binaries"`` and ``"modules"`` lists.

    Returns:
        The result of [check_deps][sltools.io.check_dependencies.check_deps].
    """
    if dep_struct is None:
        dep_struct = {}
    return check_deps(dep_struct.get("binaries", ()), dep_struct.get("modules", ()))
