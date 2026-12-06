import io
import os
from contextlib import redirect_stdout
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from astropy.io import fits

from sltools.coordinate.wcs_conversion import radec2xy, xy2radec
from sltools.io.check_dependencies import check_deps, check_dependencies


ROOT = Path(__file__).resolve().parents[1]


class Workflows(unittest.TestCase):
    def test_fits_coordinates(self):
        header = fits.Header({
            "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
            "CRVAL1": 150.0, "CRVAL2": -35.0, "CRPIX1": 8.0, "CRPIX2": 16.0,
            "CDELT1": -0.0001, "CDELT2": 0.0002,
        })
        np.testing.assert_allclose(xy2radec(header, 8, 16), (150, -35))
        np.testing.assert_allclose(radec2xy(header, 150, -35), (8, 16))
        sky = xy2radec(header, 9.5, 13.5)
        np.testing.assert_allclose(radec2xy(header, *sky), (9.5, 13.5))

    def test_mask_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "src.fits"
            mask = Path(tmp) / "mask.fits"
            fits.writeto(src, np.array([[1, 2], [3, 4]]), fits.Header({"OBJECT": "example"}))
            fits.writeto(mask, np.array([[0, -1], [2, 0]]))
            command = [sys.executable, "-m", "sltools.cli.mask", src, mask, "9"]
            result = subprocess.run(command, capture_output=True, check=True)
            with fits.open(io.BytesIO(result.stdout)) as hdus:
                np.testing.assert_array_equal(hdus[0].data, [[1, 9], [9, 4]])
                self.assertEqual(hdus[0].header["OBJECT"], "example")
                self.assertEqual(hdus[0].verify_checksum(), 1)
            np.testing.assert_array_equal(fits.getdata(src), [[1, 2], [3, 4]])
            fits.writeto(mask, np.zeros((1, 2)), overwrite=True)
            error = subprocess.run(command, capture_output=True)
            self.assertEqual(error.returncode, 1)
            self.assertIn(b"dimensions", error.stderr)
            self.assertFalse(error.stdout)

    def test_dependencies(self):
        self.assertTrue(check_dependencies({"binaries": [sys.executable], "modules": ["math"]}))
        with redirect_stdout(io.StringIO()) as output:
            self.assertFalse(check_deps(binaries=["missing-sltools-test-binary"]))
        self.assertIn("missing-sltools-test-binary", output.getvalue())

    def test_psfex_wrapper(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "input.cat").touch()
            (path / "model.cfg").touch()
            executable = path / "psfex"
            executable.write_text(
                '#!/bin/sh\n'
                'test -L "$1" && test "$2" = -c && test -f "$3" && '
                'test "$4" = -NTHREADS && test "$5" = 2\n'
            )
            executable.chmod(0o755)
            env = dict(os.environ, PATH=f"{path}:{os.environ['PATH']}", PYTHONPATH=str(ROOT))
            command = [sys.executable, "-m", "sltools.cli.psfex", "input.cat", "-c", "model.cfg", "-nproc", "2"]
            subprocess.run(command, cwd=path, env=env, capture_output=True, check=True)
            executable.write_text("#!/bin/sh\nexit 7\n")
            result = subprocess.run(command, cwd=path, env=env, capture_output=True)
            self.assertEqual(result.returncode, 7)
