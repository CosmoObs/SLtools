import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from astropy.io import fits

from sltools.image import imcp, sextractor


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


class SegStamp(unittest.TestCase):
    def test_stamp_keeps_only_the_object_pixels(self):
        # Object 2 is a ring around object 1, so it enters object 1's bounding box.
        y, x = np.mgrid[:60, :60]
        radius = np.hypot(x - 30, y - 30)
        segmentation = np.where(radius < 6, 1, np.where((radius > 5) & (radius < 12), 2, 0))
        objects = np.where(segmentation > 0, 10.0 + radius, 0.0)
        # Object 1 stretches to the ring's edge on one row, widening its box.
        segmentation[30, 31:41] = 1
        stamp, _ = imcp.segstamp(segmentation, 1, objimg=objects)
        self.assertEqual(np.count_nonzero(stamp), np.count_nonzero(segmentation == 1))
        self.assertAlmostEqual(stamp.sum(), objects[segmentation == 1].sum(), places=6)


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



class Image2StampsImport(unittest.TestCase):
    def test_import_does_not_require_sextractor(self):
        result = subprocess.run([sys.executable, "-c", "import sltools.pipelines.image2stamps"],
                                env={**os.environ, "PATH": ""}, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


class CompareImageVsStampsRegions(unittest.TestCase):
    def test_invalid_regions_keep_previous_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            star_field(Path(tmp) / "field.fits")
            (Path(tmp) / "field.reg").write_text("fk5\ncircle(150.001,2.001,1\")\n")
            (Path(tmp) / "Whole_image.fits").write_text("execução anterior")
            result = subprocess.run([sys.executable, "-m",
                                     "sltools.pipelines.finders.compare_ImagevsStamps",
                                     "field.reg", "field.fits"],
                                    cwd=tmp, capture_output=True, text=True)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertIn("fk5", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertTrue((Path(tmp) / "Whole_image.fits").exists())


@unittest.skipUnless(SEXTRACTOR, "requires SExtractor (sex or source-extractor)")
class Image2Stamps(unittest.TestCase):
    def run_command(self, tmp, *options, image="field.fits"):
        star_field(Path(tmp) / "field.fits")
        (Path(tmp) / "stamps.param").write_text("X_IMAGE\nY_IMAGE\nFLUX_AUTO\n")
        result = subprocess.run([sys.executable, "-m", "sltools.pipelines.image2stamps",
                                 "-p", "stamps.param", "--outdir", "out", *options, image],
                                cwd=tmp, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        segmentation = fits.getdata(next(Path(tmp).rglob("*_seg.fits")))
        return sorted((Path(tmp) / "out").glob("pstamp_*.fits")), segmentation

    def assert_stamp_matches(self, stamp, segmentation):
        number = int(stamp.stem.split("_")[-1])
        self.assertEqual(np.count_nonzero(fits.getdata(stamp)), np.count_nonzero(segmentation == number))

    def test_writes_one_stamp_per_object(self):
        with tempfile.TemporaryDirectory() as tmp:
            stamps, segmentation = self.run_command(tmp)
            self.assertEqual(len(stamps), segmentation.max())
            self.assertGreaterEqual(len(stamps), 3)
            for stamp in stamps:
                self.assert_stamp_matches(stamp, segmentation)

    def test_reads_sextractor_options_from_config_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Sem o arquivo, o SExtractor acha as 3 estrelas; com este limiar, só a mais brilhante.
            (Path(tmp) / "se.ini").write_text("[default]\nDETECT_THRESH = 150\nFILTER = N\n")
            stamps, segmentation = self.run_command(tmp, "-c", "se.ini")
            self.assertEqual(len(stamps), 1)
            self.assertEqual(segmentation.max(), 1)
            self.assertEqual(segmentation[50, 60], 1)
            for stamp in stamps:
                self.assert_stamp_matches(stamp, segmentation)

    def test_position_without_object_writes_no_stamp(self):
        with tempfile.TemporaryDirectory() as tmp:
            star_field(Path(tmp) / "field.fits")
            (Path(tmp) / "stamps.param").write_text("X_IMAGE\nY_IMAGE\nFLUX_AUTO\n")
            result = subprocess.run([sys.executable, "-m", "sltools.pipelines.image2stamps",
                                     "-p", "stamps.param", "--outdir", "out",
                                     "--xo", "0", "--yo", "50", "field.fits"],
                                    cwd=tmp, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("No objects", result.stdout)
            self.assertEqual(list((Path(tmp) / "out").glob("pstamp_*")), [])

    def test_accepts_an_absolute_image_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            stamps, segmentation = self.run_command(tmp, image=str(Path(tmp) / "field.fits"))
            self.assertEqual(len(stamps), segmentation.max())

    def test_run_returns_stamps_of_the_objects_at_the_centroids(self):
        from sltools.pipelines import image2stamps

        with tempfile.TemporaryDirectory() as tmp:
            cwd = os.getcwd()
            os.chdir(tmp)
            try:
                star_field("field.fits")
                out = image2stamps.run("field.fits", centroids=[(60, 50), (5, 5)],
                                       params=["X_IMAGE"], args={"DETECT_THRESH": "5", "FILTER": "N"})
                segmentation = fits.getdata("field_seg.fits")
            finally:
                os.chdir(cwd)
        self.assertEqual(list(out["IDs"]), [segmentation[50, 60], 0])
        self.assertEqual(np.count_nonzero(out["images"][0]),
                         np.count_nonzero(segmentation == segmentation[50, 60]))
        self.assertIsNone(out["images"][1])

    def test_picks_the_object_at_the_given_position(self):
        with tempfile.TemporaryDirectory() as tmp:
            stamps, segmentation = self.run_command(tmp, "--xo", "60", "--yo", "50")
            self.assertEqual(len(stamps), 1)
            self.assertEqual(int(stamps[0].stem.split("_")[-1]), segmentation[50, 60])
            self.assert_stamp_matches(stamps[0], segmentation)


@unittest.skipUnless(SEXTRACTOR, "requires SExtractor (sex or source-extractor)")
class CompareImageVsStamps(unittest.TestCase):
    def run_in(self, tmp, regions, shape=(41, 41), image="field.fits"):
        from sltools.catalog.ascii_data import write_ds9cat
        from sltools.pipelines.finders import compare_ImagevsStamps

        cwd = os.getcwd()
        os.chdir(tmp)
        try:
            xs, ys = zip(*regions)
            write_ds9cat(x=list(xs), y=list(ys), outputfile="field.reg")
            compare_ImagevsStamps.run("field.reg", image, preset="", shape=shape,
                                      args={"DETECT_THRESH": "5", "FILTER": "N"})
            return {name: fits.getdata(name, 1 if name.endswith(".fit") else 0)
                    for name in ("Whole_image.fits", "Whole_image.fit",
                                 "Stamps_compose.fits", "Stamps_compose.fit")}
        finally:
            os.chdir(cwd)

    def test_run_without_objects_replaces_previous_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            star_field(Path(tmp) / "field.fits")
            self.run_in(tmp, [(61, 51)])
            out = self.run_in(tmp, [(30, 170)])
        self.assertEqual(len(out["Whole_image.fit"]), 0)
        self.assertEqual(len(out["Stamps_compose.fit"]), 0)
        self.assertIn("FILENAME", out["Stamps_compose.fit"].names)
        self.assertFalse(out["Stamps_compose.fits"].any())

    def test_regions_on_the_same_object_are_composed_once(self):
        with tempfile.TemporaryDirectory() as tmp:
            star_field(Path(tmp) / "field.fits")
            out = self.run_in(tmp, [(61, 51), (62, 51)])
        self.assertEqual(len(out["Whole_image.fit"]), 1)
        self.assertEqual(len(out["Stamps_compose.fit"]), 1)
        self.assertAlmostEqual(out["Stamps_compose.fits"].max(), out["Whole_image.fits"].max(),
                               delta=0.05 * out["Whole_image.fits"].max())

    def test_stamps_larger_than_the_field_of_an_integer_image(self):
        with tempfile.TemporaryDirectory() as tmp:
            star_field(Path(tmp) / "float.fits")
            fits.writeto(Path(tmp) / "field.fits", fits.getdata(Path(tmp) / "float.fits").astype("i2"))
            out = self.run_in(tmp, [(61, 51)], shape=(260, 220))
        self.assertEqual(out["Stamps_compose.fits"].shape, (200, 240))
        self.assertEqual(len(out["Stamps_compose.fit"]), 1)
        self.assertEqual(np.unravel_index(np.argmax(out["Stamps_compose.fits"]), (200, 240)), (50, 60))

    def test_segments_the_whole_image_and_the_stamps(self):
        from sltools.catalog.ascii_data import write_ds9cat
        from sltools.pipelines.finders import compare_ImagevsStamps

        with tempfile.TemporaryDirectory() as tmp:
            cwd = os.getcwd()
            os.chdir(tmp)
            try:
                star_field("field.fits")
                # Duas estrelas, em pixels FITS (origem 1), e um ponto vazio.
                write_ds9cat(x=[61, 181, 30], y=[51, 151, 170], outputfile="field.reg")
                compare_ImagevsStamps.run("field.reg", "field.fits", preset="", shape=(41, 41),
                                          args={"DETECT_THRESH": "5", "FILTER": "N"})
                whole = fits.getdata("Whole_image.fits")
                whole_table = fits.getdata("Whole_image.fit", 1)
                stamps = fits.getdata("Stamps_compose.fits")
                stamps_table = fits.getdata("Stamps_compose.fit", 1)
                segmentation = fits.getdata("field_seg.fits")
                objects = fits.getdata("field_obj.fits")  # imagem sem o fundo do céu
            finally:
                os.chdir(cwd)

        selected = np.isin(segmentation, [segmentation[50, 60], segmentation[150, 180]])
        np.testing.assert_array_equal(whole, np.where(selected, objects, 0))
        self.assertEqual(len(whole_table), 2)
        self.assertEqual(len(stamps_table), 2)
        self.assertEqual(list(stamps_table["filename"]), ["field_ps0.fits", "field_ps1.fits"])
        # Os objetos segmentados nos selos voltam às posições das estrelas no campo.
        self.assertEqual(np.unravel_index(np.argmax(stamps), stamps.shape), (50, 60))
        self.assertGreater(stamps[150, 180], 0)
        self.assertEqual(stamps[170, 29], 0)


class EyeScanRegions(unittest.TestCase):
    def test_rejects_regions_in_sky_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            star_field(Path(tmp) / "field.fits")
            (Path(tmp) / "field.reg").write_text("fk5\ncircle(150.001,2.001,1\")\n")
            result = subprocess.run([sys.executable, "-m", "sltools.pipelines.eyescan",
                                     "field.reg", "field.fits"],
                                    cwd=tmp, capture_output=True, text=True)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertIn("fk5", result.stderr)
            self.assertNotIn("Traceback", result.stderr)


@unittest.skipUnless(SEXTRACTOR, "requires SExtractor (sex or source-extractor)")
class EyeScan(unittest.TestCase):
    ARGS = {"DETECT_THRESH": "5", "FILTER": "N"}

    def run_in(self, tmp, regions, shape=(41, 41), args=ARGS):
        from sltools.catalog.ascii_data import write_ds9cat
        from sltools.pipelines import eyescan

        cwd = os.getcwd()
        os.chdir(tmp)
        try:
            xs, ys = zip(*regions)
            write_ds9cat(x=list(xs), y=list(ys), outputfile="field.reg")
            eyescan.run("field.reg", "field.fits", args=args, shape=shape)
            if not Path("field_arcscat.fits").exists():
                return None
            return fits.getdata("field_arcscat.fits", 1)
        finally:
            os.chdir(cwd)

    def field(self, tmp):
        star_field(Path(tmp) / "field.fits")
        fits.setval(Path(tmp) / "field.fits", "CRPIX1", value=1.0)
        fits.setval(Path(tmp) / "field.fits", "CRPIX2", value=1.0)
        return fits.getdata(Path(tmp) / "field.fits")

    def test_stamps_arcs_and_table_for_each_region(self):
        with tempfile.TemporaryDirectory() as tmp:
            image = self.field(tmp)
            # Regiões em pixels FITS (origem 1) sobre as estrelas em (60, 50) e (180, 150).
            table = self.run_in(tmp, [(61, 51), (181, 151)])
            stamps = [fits.getdata(Path(tmp) / f"field_pstamp_{x}_{y}.fits", header=True)
                      for x, y in [(61, 51), (181, 151)]]
            arc = fits.getdata(Path(tmp) / "field_nrstArc_181_151.fits")
            segmentation = fits.getdata(Path(tmp) / "field_pstamp_181_151_seg.fits")
        self.assertEqual(list(table["FILENAME"]), ["field_pstamp_61_51.fits", "field_pstamp_181_151.fits"])
        np.testing.assert_allclose(table["X_IMAGE"], 21, atol=0.5)  # centro do selo, origem 1
        np.testing.assert_array_equal(stamps[0][0], image[30:71, 40:81])
        np.testing.assert_array_equal(stamps[1][0], image[130:171, 160:201])
        # Cada selo desloca o WCS da imagem original, não o do selo anterior.
        self.assertEqual(stamps[1][1]["CRPIX1"], 1.0 - 160)
        selected = segmentation == segmentation[20, 20]
        np.testing.assert_array_equal(arc, np.where(selected, stamps[1][0], 0))

    def test_nearest_object_to_the_stamp_center(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.field(tmp)
            # 8 pixels à direita da estrela em (120, 100); o selo também contém as
            # estrelas em (60, 50) e (180, 150).
            table = self.run_in(tmp, [(129, 101)], shape=(161, 161))
        self.assertEqual(len(table), 1)
        self.assertAlmostEqual(table["X_IMAGE"][0], 73, delta=0.5)
        self.assertAlmostEqual(table["Y_IMAGE"][0], 81, delta=0.5)

    def test_region_without_objects_is_skipped(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.field(tmp)
            table = self.run_in(tmp, [(31, 171), (61, 51)], shape=(21, 21))
        self.assertEqual(list(table["FILENAME"]), ["field_pstamp_61_51.fits"])

    def test_sextractor_arguments_are_used(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.field(tmp)
            # Com este limiar, só a estrela mais brilhante, em (60, 50), é detectada.
            table = self.run_in(tmp, [(181, 151)], args={"DETECT_THRESH": "150", "FILTER": "N"})
        self.assertIsNone(table)


if __name__ == "__main__":
    unittest.main()
