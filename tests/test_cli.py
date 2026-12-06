import importlib.metadata
import subprocess
import sys
import unittest


COMMANDS = {
    "mask": "sltools.cli.mask:main",
    "imcp": "sltools.cli.imcp:main",
    "sextractor": "sltools.cli.sextractor:main",
    "segobj2pstamp": "sltools.cli.segobj2pstamp:main",
    "psfex-run": "sltools.cli.psfex:main",
}


class Commands(unittest.TestCase):
    def test_entry_points(self):
        # Also guards against a "psfex" command, which would shadow the PSFEx executable.
        scripts = {ep.name: ep.value
                   for ep in importlib.metadata.entry_points(group="console_scripts")
                   if ep.dist is not None and ep.dist.name == "sltools"}
        self.assertEqual(scripts, COMMANDS)

    def test_help(self):
        for target in COMMANDS.values():
            module = target.split(":")[0]
            with self.subTest(module=module):
                result = subprocess.run([sys.executable, "-m", module, "--help"],
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
