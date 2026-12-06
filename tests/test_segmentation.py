import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from astropy.io import fits

from sltools.image import sextractor


ROOT = Path(__file__).resolve().parents[1]
SEXTRACTOR = shutil.which("sex") or shutil.which("source-extractor")


def star_field(path):
    rng = np.random.default_rng(3)
    image = rng.normal(100, 5, (200, 240))
    y, x = np.mgrid[:200, :240]
    sigma = 1.5
    for cx, cy, flux in [(60, 50, 2e4), (180, 150, 1e4), (120, 100, 5e3)]:
        image += flux / (2 * np.pi * sigma**2) * np.exp(-((x - cx)**2 + (y - cy)**2) / (2 * sigma**2))
    fits.writeto(path, image.astype("f4"))


@unittest.skipUnless(SEXTRACTOR, "requires SExtractor (sex or source-extractor)")
class Segmentation(unittest.TestCase):
    def test_object_stamp_matches_segmentation(self):
        with tempfile.TemporaryDirectory() as tmp:
            cwd = os.getcwd()
            os.chdir(tmp)
            try:
                star_field("field.fits")
                # 'CHECKIMAGE_TYPE': 'NONE' imita um default.sex: o modo de segmentação deve prevalecer.
                out = sextractor.run_segobj("field.fits", params=["X_IMAGE", "Y_IMAGE", "FLUX_AUTO"],
                                            args={"CHECKIMAGE_TYPE": "NONE", "FILTER": "N", "DETECT_THRESH": "5"},
                                            quiet=True)
                self.assertTrue(out)
                catalog = fits.getdata(out["CATALOG"], 1)
                self.assertEqual(len(catalog), 3)
                brightest = catalog[np.argmax(catalog["FLUX_AUTO"])]
                self.assertAlmostEqual(brightest["X_IMAGE"], 61, delta=0.5)  # FITS: origem 1
                self.assertAlmostEqual(brightest["Y_IMAGE"], 51, delta=0.5)

                command = [sys.executable, "-m", "sltools.cli.segobj2pstamp", "-o", "stamp.fits",
                           out["OBJECTS"], out["SEGMENTATION"], str(brightest["NUMBER"])]
                subprocess.run(command, check=True, capture_output=True)
                stamp = fits.getdata("stamp.fits")
                segmentation = fits.getdata(out["SEGMENTATION"])
                objects = fits.getdata(out["OBJECTS"])
                selected = segmentation == brightest["NUMBER"]
                self.assertEqual(np.count_nonzero(stamp), np.count_nonzero(selected))
                self.assertAlmostEqual(stamp.sum(), objects[selected].sum(), places=2)
            finally:
                os.chdir(cwd)


if __name__ == "__main__":
    unittest.main()
