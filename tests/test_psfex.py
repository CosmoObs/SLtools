import glob
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[1]
SEXTRACTOR = shutil.which("sex") or shutil.which("source-extractor")
PSFEX = shutil.which("psfex")


@unittest.skipUnless(SEXTRACTOR and PSFEX, "requires SExtractor and PSFEx")
class PSFExRun(unittest.TestCase):
    def test_recovers_gaussian_fwhm(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            rng = np.random.default_rng(1)
            size, fwhm = 512, 3.0
            image = rng.normal(100, 5, (size, size))
            y, x = np.mgrid[:size, :size]
            sigma = fwhm / 2.3548
            for _ in range(150):
                cx, cy = rng.uniform(20, size - 20, 2)
                flux = rng.uniform(2e3, 2e4)
                image += flux / (2 * np.pi * sigma**2) * np.exp(-((x - cx)**2 + (y - cy)**2) / (2 * sigma**2))
            fits.writeto(path / "stars.fits", image.astype("f4"), fits.Header({"GAIN": 1.0}))

            (path / "psf.param").write_text(
                "X_IMAGE\nY_IMAGE\nFLUX_APER(1)\nFLUXERR_APER(1)\nFLUX_RADIUS\n"
                "ELONGATION\nFLAGS\nSNR_WIN\nVIGNET(25,25)\n")
            subprocess.run(
                [SEXTRACTOR, "stars.fits", "-c", os.devnull, "-CATALOG_TYPE", "FITS_LDAC",
                 "-CATALOG_NAME", "stars.cat", "-PARAMETERS_NAME", "psf.param", "-FILTER", "N",
                 "-PHOT_APERTURES", "10", "-SATUR_LEVEL", "1e9", "-VERBOSE_TYPE", "QUIET"],
                cwd=path, check=True, capture_output=True)

            config = subprocess.run([PSFEX, "-dd"], capture_output=True, text=True, check=True).stdout
            overrides = {"CHECKPLOT_TYPE": "NONE", "CHECKIMAGE_TYPE": "NONE", "PSF_SAMPLING": "1.0"}
            lines = []
            for line in config.splitlines():
                key = line.split()[0] if line.split() else ""
                lines.append(f"{key} {overrides[key]}" if key in overrides else line)
            (path / "default.psfex").write_text("\n".join(lines) + "\n")

            env = dict(os.environ, PYTHONPATH=str(ROOT))
            subprocess.run([sys.executable, "-m", "sltools.cli.psfex", "stars.cat", "-c", "default.psfex",
                            "-nproc", "2"], cwd=path, env=env, check=True, capture_output=True)
            [model] = glob.glob(str(path / "psfex-*" / "stars.psf"))
            header = fits.getheader(model, 1)
            self.assertAlmostEqual(header["PSF_FWHM"], fwhm, delta=0.15)
            self.assertGreater(header["ACCEPTED"], 100)


if __name__ == "__main__":
    unittest.main()
