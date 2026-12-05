"""Create timestamped run directories that hold the inputs of an external program."""

import os
import shutil
from datetime import datetime

class Rundir:
    """Directory named ``<template>-<ISO timestamp>`` created in the current directory.

    Attributes:
        path: Relative path of the new directory.
    """

    def __init__(self, template: str):
        now = datetime.now().isoformat().replace(':', '')
        self.path = '%s-%s' % (template, now)
        os.mkdir(self.path)

    def _mirror(self, src, islink=False):
        name = os.path.basename(src)
        dst = '%s/%s' % (self.path, name)
        src = os.path.abspath(src)

        if islink:
            os.symlink(src, dst)
        else:
            shutil.copy2(src, dst)
        return name

    def link(self, src: str) -> str:
        """Symlink ``src`` into the directory and return the link name."""
        return self._mirror(src, islink=True)

    def copy(self, src: str) -> str:
        """Copy ``src`` into the directory, keeping metadata, and return the file name."""
        return self._mirror(src)
