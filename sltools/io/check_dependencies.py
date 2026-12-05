"""Check the programs and Python modules needed by a pipeline."""

import shutil
from importlib import import_module


def check_deps(binaries=(), modules=()):
    """Report each missing dependency and return whether all are available."""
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


def check_dependencies(dep_struct=None):
    """Accept the historical mapping with binaries and modules keys."""
    if dep_struct is None:
        dep_struct = {}
    return check_deps(dep_struct.get("binaries", ()), dep_struct.get("modules", ()))
