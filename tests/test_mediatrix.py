import importlib.util
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits


def arc(shape=(40, 60)):
    """Elongated object (id 1) with a neighbour (id 2) inside its bounding box."""
    y, x = np.mgrid[:shape[0], :shape[1]]
    ellipse = ((x - 30) / 18.0) ** 2 + ((y - 20) / 4.0) ** 2
    segmentation = np.where(ellipse < 1, 1, 0)
    segmentation[22:25, 44:47] = 2
    objects = np.where(segmentation > 0, 100.0 * np.exp(-ellipse), 0.0)
    return segmentation, objects


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "requires matplotlib")
class Mediatrix(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import matplotlib
        matplotlib.use("Agg")
        from sltools.image import mediatrix_decomposition
        cls.md = mediatrix_decomposition

    def test_default_method_decomposes_an_elongated_object(self):
        segmentation, objects = arc()
        stamp = np.where(segmentation == 1, objects, 0.0)
        data = self.md.mediatrix_decomposition_on_matrix_c(stamp)
        self.assertGreater(len(data["origin"]), 0)

    def test_plot_reads_the_object_from_segmentation_files(self):
        segmentation, objects = arc()
        with tempfile.TemporaryDirectory() as tmp:
            image = str(Path(tmp) / "field.fits")
            fits.writeto(image.replace(".fits", "_seg.fits"), segmentation.astype("i4"))
            fits.writeto(image.replace(".fits", "_obj.fits"), objects)
            stamp = np.where(segmentation == 1, objects, 0.0)
            data = self.md.mediatrix_decomposition_on_matrix_c(stamp)
            self.assertTrue(self.md.plot_mediatrix(data, image, 1))
            self.assertTrue(os.path.exists(image.replace(".fits", "_mediatrix_plot.png")))


if __name__ == "__main__":
    unittest.main()
