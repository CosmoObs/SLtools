import csv
import importlib
import importlib.util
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
