import csv
import importlib
import importlib.util
import subprocess
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits

from sltools.catalog.ascii_data import dict_to_csv, write_ds9cat


def read_rows(path):
    with open(path, newline="") as catalog:
        return list(csv.reader(catalog))


class DictToCsv(unittest.TestCase):
    def test_numpy_columns_are_written_row_by_row(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cat.csv"
            dict_to_csv({"id": ["a", "b", "c"], "x": np.array([1, 2, 3])},
                        ["id", "x"], filename=str(path))
            self.assertEqual(read_rows(path),
                             [["id", "x"], ["a", "1"], ["b", "2"], ["c", "3"]])

    def test_scalar_column_is_repeated(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cat.csv"
            dict_to_csv({"x": [1, 2], "k": 5}, ["x", "k"], filename=str(path))
            self.assertEqual(read_rows(path), [["x", "k"], ["1", "5"], ["2", "5"]])


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "requires matplotlib")
class Histbox(unittest.TestCase):
    def test_default_bins(self):
        import matplotlib
        matplotlib.use("Agg")
        from sltools.plot.distro import histbox

        fig = histbox(np.random.default_rng(0).normal(size=200))
        self.assertIsNotNone(fig)

    def test_default_bins_between_the_limits(self):
        import matplotlib
        matplotlib.use("Agg")
        from sltools.plot.distro import histbox

        # Com 1000 pontos a regra de Scott dá cerca de 20 bins, entre os limites 10 e 100.
        fig = histbox(np.random.default_rng(0).normal(size=1000))
        self.assertEqual(len(fig.axes[1].patches), 20)

    def test_default_bins_for_constant_data(self):
        import matplotlib
        matplotlib.use("Agg")
        from sltools.plot.distro import histbox

        fig = histbox(np.full(50, 3.0))
        self.assertEqual(len(fig.axes[1].patches), 10)

    def test_no_deprecated_matplotlib_api(self):
        import matplotlib
        matplotlib.use("Agg")
        from sltools.plot.distro import histbox

        with warnings.catch_warnings():
            warnings.simplefilter("error", matplotlib.MatplotlibDeprecationWarning)
            histbox(np.random.default_rng(0).normal(size=200))


class ExtendTable(unittest.TestCase):
    def test_keeps_rows_of_a_table_selected_from_another(self):
        from sltools.catalog import fits_data

        catalog = fits.BinTableHDU.from_columns([
            fits.Column(name="NUMBER", format="J", array=[1, 2, 3])])
        first = fits_data.select_entries(catalog, "NUMBER", 3)
        second = fits_data.select_entries(catalog, "NUMBER", 1)
        table = fits_data.extend_tbHDU(first, second)
        self.assertEqual(list(table.data["NUMBER"]), [3, 1])


class DS9Regions(unittest.TestCase):
    def read(self, text):
        from sltools.catalog.ascii_data import read_ds9cat

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r.reg"
            path.write_text(text)
            return read_ds9cat(str(path))

    def test_region_without_color_gets_the_default(self):
        regions = self.read("image\ncircle(10,20,3)\ncircle(5,6,2) # color=red\ncircle(7,8,2)\n")
        self.assertEqual(regions["color"], ["green", "red", "green"])
        self.assertEqual((regions["x"], regions["y"], regions["size"]), ([10, 5, 7], [20, 6, 8], [3, 2, 2]))

    def test_global_color_is_the_default(self):
        regions = self.read("global color=cyan width=1\nimage\ncircle(10,20,3)\n")
        self.assertEqual(regions["color"], ["cyan"])

    def test_coordinate_system_of_each_region(self):
        regions = self.read("circle(1,2,3)\nimage\nbox(4,5,6,7,0)\nfk5;circle(150.5,2.5,1\")\n")
        self.assertEqual(regions["system"], ["physical", "image", "fk5"])
        self.assertEqual(regions["x"][2], 150.5)

    def test_hyphenated_system_and_uppercase_shapes(self):
        regions = self.read("fk4-no-e\ncircle(150,2,1\")\nimage\nCIRCLE(1,2,3)\nBox(4,5,6,7,0)\n")
        self.assertEqual(regions["system"], ["fk4-no-e", "image", "image"])
        self.assertEqual(regions["marker"], ["circle", "circle", "box"])

    def test_image_positions_without_system_are_physical(self):
        from sltools.catalog.ascii_data import ds9_image_positions

        self.assertEqual(ds9_image_positions({"x": [5], "y": [5]}, (20, 20)), [(4, 4)])

    def test_image_positions_are_array_indices(self):
        from sltools.catalog.ascii_data import ds9_image_positions

        regions = self.read("image\ncircle(1,1,3)\ncircle(10.4,5.6,3)\n")
        self.assertEqual(ds9_image_positions(regions, (6, 10)), [(0, 0), (9, 5)])

    def test_image_positions_reject_sky_and_outside_regions(self):
        from sltools.catalog.ascii_data import ds9_image_positions

        with self.assertRaisesRegex(ValueError, "fk5"):
            ds9_image_positions(self.read("fk5\ncircle(150,2,1\")\n"), (6, 10))
        with self.assertRaisesRegex(ValueError, "outside"):
            ds9_image_positions(self.read("image\ncircle(11,1,3)\n"), (6, 10))

    def test_physical_regions_need_an_identity_transform(self):
        from sltools.catalog.ascii_data import ds9_image_positions

        regions = self.read("physical\ncircle(2,3,1)\n")
        self.assertEqual(ds9_image_positions(regions, (6, 10)), [(1, 2)])
        with self.assertRaisesRegex(ValueError, "physical"):
            ds9_image_positions(regions, (6, 10), fits.Header({"LTV1": -100.0}))


class NearestNeighbour(unittest.TestCase):
    def test_plain_tuples(self):
        from sltools.catalog.table_matching import nearest_neighbour

        near = nearest_neighbour([(21, 21), (0, 0)], [(5, 5), (20, 22), (1, 0)])
        self.assertEqual([int(index) for index, _ in near], [1, 2])
        np.testing.assert_allclose([distance for _, distance in near], [np.sqrt(2), 1])


class CentroidToId(unittest.TestCase):
    def test_position_outside_the_image_has_no_object(self):
        from sltools.image.segmentation_ids import centroid2id

        segmentation = np.zeros((5, 5), dtype="i4")
        segmentation[:, -1] = 7
        self.assertEqual(centroid2id(segmentation, (4, 2)), 7)
        self.assertEqual(centroid2id(segmentation, (-1, 2)), 0)
        self.assertEqual(centroid2id(segmentation, (2, 5)), 0)


class DictToTable(unittest.TestCase):
    def test_column_formats(self):
        from sltools.catalog import fits_data

        table = fits_data.dict_to_tbHDU({"i": [16777217, 2], "f": [1.5, 2], "b": [True, False],
                                         "n": np.array([1, 2], dtype="i2"),
                                         "s": ["a" * 50, "b"]})
        formats = {column.name: column.format for column in table.columns}
        self.assertEqual(formats, {"I": "K", "F": "D", "B": "L", "N": "J", "S": "50A"})
        self.assertEqual(list(table.data["I"]), [16777217, 2])
        self.assertEqual(table.data["S"][0], "a" * 50)

    def test_text_entries_go_to_the_header(self):
        from sltools.catalog import fits_data

        table = fits_data.dict_to_tbHDU({"filename": "field.fits", "x": [1.0, 2.0]}, "tabela")
        self.assertEqual(table.header["FILENAME"], "field.fits")
        self.assertEqual(list(table.data["X"]), [1.0, 2.0])


class ObjsReading(unittest.TestCase):
    def test_correlate_tables_reads_rows_of_the_objects_at_the_centroids(self):
        from sltools.pipelines.objs_reading import correlate_SEtables

        segmentation = np.zeros((20, 30), dtype="i4")
        segmentation[2:6, 3:8] = 1
        segmentation[10:15, 20:25] = 2
        catalog = fits.BinTableHDU.from_columns([
            fits.Column(name="NUMBER", format="J", array=[1, 2]),
            fits.Column(name="FLUX", format="D", array=[10.0, 20.0])])
        with tempfile.TemporaryDirectory() as tmp:
            image = str(Path(tmp) / "field.fits")
            fits.writeto(image.replace(".fits", "_seg.fits"), segmentation)
            catalog.writeto(image.replace(".fits", "_cat.fit"))
            table = correlate_SEtables([image, image], [(22, 12), (4, 3)])
        self.assertEqual(list(table.data["NUMBER"]), [2, 1])
        self.assertEqual(list(table.data["FLUX"]), [20.0, 10.0])


class TableMatching(unittest.TestCase):
    def test_command_line_matches_region_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            write_ds9cat([10, 50, 90], [10, 50, 90], size=[5, 5, 5],
                         outputfile=str(Path(tmp) / "check.reg"))
            write_ds9cat([11, 52, 200], [10, 49, 200], size=[5, 5, 5],
                         outputfile=str(Path(tmp) / "truth.reg"))
            result = subprocess.run(
                [sys.executable, "-m", "sltools.catalog.table_matching", "-r", "5",
                 "-o", "matched", "check.reg", "truth.reg"],
                cwd=tmp, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            header = fits.getheader(Path(tmp) / "matched.fit", 1)
            self.assertEqual((header["NTRUE"], header["NFALSE"]), (2, 1))
            self.assertTrue((Path(tmp) / "matched.reg").exists())


class LegacyImports(unittest.TestCase):
    def test_segmentation_pipelines_import(self):
        importlib.import_module("sltools.pipelines.ds92stamps")
        importlib.import_module("sltools.pipelines.finders.compare_ImagevsStamps")


@unittest.skipUnless(importlib.util.find_spec("scipy"), "requires scipy")
class CrossSection(unittest.TestCase):
    APPLICATIONS = str(Path(__file__).resolve().parents[1] / "aplicacoes")

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, cls.APPLICATIONS)

    @classmethod
    def tearDownClass(cls):
        sys.path.remove(cls.APPLICATIONS)

    def test_sigma_matches_reference(self):
        # Reference from integrate.quad with epsabs=1e-14, epsrel=1e-13.
        cs = importlib.import_module("inversao.pipelines.cross_section_sep")
        ell = 0.4
        a, b = np.sqrt(1.0 / (1.0 - ell)), np.sqrt(1.0 - ell)
        self.assertAlmostEqual(cs.sigma(a, b, 0.1, 10.0) / 6.8990690337e-06, 1.0, delta=1e-9)


@unittest.skipUnless(all(importlib.util.find_spec(m) for m in ("scipy", "matplotlib")),
                     "requires scipy and matplotlib")
class CrossSectionCommand(unittest.TestCase):
    APPLICATIONS = str(Path(__file__).resolve().parents[1] / "aplicacoes")

    def run_command(self, *args, cwd):
        return subprocess.run([sys.executable, "-m", "inversao.pipelines.cross_section", *args],
                              cwd=cwd, capture_output=True, text=True,
                              env={**__import__("os").environ, "PYTHONPATH": self.APPLICATIONS})

    def test_help_does_not_compute(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = self.run_command("--help", cwd=tmp)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("--npts", result.stdout)
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_writes_the_three_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = self.run_command("--npts", "2", "--outdir", "saida", cwd=tmp)
            self.assertEqual(result.returncode, 0, result.stderr)
            for n in (1, 2, 3):
                table = np.loadtxt(Path(tmp) / "saida" / f"cross_section{n}_e0.4.txt")
                self.assertEqual(table.shape, (2, 2))
                np.testing.assert_allclose(table[:, 0], [0.1, 0.15])
            sigma = np.loadtxt(Path(tmp) / "saida" / "cross_section1_e0.4.txt")[0, 1]
            self.assertAlmostEqual(sigma / 6.8990690337e-06, 1.0, delta=1e-9)
