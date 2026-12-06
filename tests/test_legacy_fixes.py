import csv
import importlib
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from sltools.catalog.ascii_data import dict_to_csv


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
