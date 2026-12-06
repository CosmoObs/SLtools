import contextlib
import importlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits

CS82 = str(Path(__file__).resolve().parents[1] / "aplicacoes" / "cs82")
HAS_FIT_DEPS = all(importlib.util.find_spec(m) for m in ("scipy", "matplotlib"))

# Completeness 1 / (1 + exp((m - 24) / 0.3)): 90% at 24 + 0.3 ln(1/9) = 23.34.
TRUE_LIMIT_90 = 24.0 + 0.3 * np.log(1 / 9)
HEADER_INFO = {"CRVAL1": 10.5, "CRVAL2": -0.5, "SEEING": 0.65, "TEXPTIME": 1800.0,
               "SEXBKGND": 0.1, "SEXBKDEV": 2.0, "MAGZP": 30.0, "MAGZPERR": 0.01}


def setUpModule():
    sys.path.insert(0, CS82)


def tearDownModule():
    sys.path.remove(CS82)


def magnitudes(seed=0, n=60000, slope=0.3, lo=16.0, hi=27.0):
    """Number counts N(m) ∝ 10^(slope m), thinned by the completeness above."""
    rng = np.random.default_rng(seed)
    k = slope * np.log(10)
    mag = np.log(np.exp(k * lo) + rng.uniform(size=n) * (np.exp(k * hi) - np.exp(k * lo))) / k
    return mag[rng.uniform(size=n) < 1 / (1 + np.exp((mag - 24.0) / 0.3))]


def objects_hdu(name=None):
    mag = magnitudes()
    columns = [fits.Column(name="MAG_AUTO", format="D", array=mag),
               fits.Column(name="MAGERR_AUTO", format="D", array=np.full(mag.size, 0.05)),
               fits.Column(name="CLASS_STAR", format="D", array=np.full(mag.size, 0.1)),
               fits.Column(name="FLAGS", format="J", array=np.zeros(mag.size, dtype=int))]
    return fits.BinTableHDU.from_columns(columns, name=name)


def ldac_header_hdu():
    header = fits.Header()
    for key, value in HEADER_INFO.items():
        header[key] = (value, "test value")
    cards = header.tostring()
    column = fits.Column(name="Field Header Card", format=f"{len(cards)}A",
                         array=np.array([cards]))
    return fits.BinTableHDU.from_columns([column], name="LDAC_IMHEAD")


def ldac_catalog():
    return fits.HDUList([fits.PrimaryHDU(), ldac_header_hdu(), objects_hdu("LDAC_OBJECTS")])


def plain_catalog():
    primary = fits.PrimaryHDU()
    for key in ("CRVAL1", "CRVAL2", "SEEING"):
        primary.header[key] = HEADER_INFO[key]
    return fits.HDUList([primary, objects_hdu()])


class Ldac(unittest.TestCase):
    def test_detects_ldac_catalog(self):
        ldac = importlib.import_module("ldac")
        self.assertTrue(ldac.check_if_ldac(ldac_catalog()))

    def test_plain_catalog_with_two_hdus_is_not_ldac(self):
        ldac = importlib.import_module("ldac")
        self.assertFalse(ldac.check_if_ldac(plain_catalog()))

    def test_reads_header_entry(self):
        ldac = importlib.import_module("ldac")
        cards = ldac_catalog()[1].data[0][0]
        self.assertEqual(ldac.get_entry_ldac_header(cards, "SEEING"), "0.65")


@unittest.skipUnless(HAS_FIT_DEPS, "requires scipy and matplotlib")
class MagPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import matplotlib
        matplotlib.use("Agg")
        cls.module = importlib.import_module("mag_pipeline")

    def run_pipeline(self, catalog, filename):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / filename
            catalog.writeto(path)
            with contextlib.redirect_stdout(io.StringIO()):
                result = self.module.mag_pipeline(
                    str(path), ["MAG_AUTO", "MAGERR_AUTO"], tmp, 21.0, 0.1,
                    True, True, True, 5.0, 0.95, 16.0, 27.0)
            plots = sorted(p.name for p in (Path(tmp) / "Plots").iterdir())
        return result, plots

    def test_ldac_catalog_limit_and_plot(self):
        result, plots = self.run_pipeline(ldac_catalog(), "S82p10p_y.V2.7A.cat")
        self.assertEqual(len(result), 19)
        self.assertEqual(result[0], "S82p10p")
        self.assertEqual(float(result[3]), 0.65)
        self.assertAlmostEqual(float(result[13]), TRUE_LIMIT_90, delta=0.3)
        self.assertEqual(plots, ["S82p10p_gal_bins_0.1_S2N_5_stell_0.95.png"])

    def test_plain_catalog(self):
        result, _ = self.run_pipeline(plain_catalog(), "catalog.fits")
        self.assertEqual(result[0], "full")
        self.assertEqual(float(result[3]), 0.65)
        self.assertAlmostEqual(float(result[13]), TRUE_LIMIT_90, delta=0.3)


@unittest.skipUnless(importlib.util.find_spec("scipy"), "requires scipy")
class MagLimit(unittest.TestCase):
    def test_invalid_range_is_reported_on_stderr(self):
        maglimit = importlib.import_module("maglimit")
        stderr = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(stderr):
            with self.assertRaises(SystemExit):
                maglimit.get_mag_limit_counts(magnitudes(), 0.1, minf=22.0, msup=21.0)
        self.assertIn("msup must be larger than minf", stderr.getvalue())

    def test_empty_bins_in_fit_range_are_skipped(self):
        # ~700 objects per sample: bins brighter than ~19 are empty, and a zero
        # Poisson error would get infinite weight in the fit. One sample has a
        # scatter of ~0.5 mag, so the check uses the mean of ten.
        maglimit = importlib.import_module("maglimit")
        limits, empty_bins = [], 0
        for seed in range(10):
            mag = magnitudes(seed=seed, n=5000)
            counts = maglimit.create_counts_data(mag, 0.2)
            empty_bins += (counts[1][counts[0] > 18.0] == 0).sum()
            limits.append(maglimit.get_mag_limit_counts(mag, 0.2, minf=18.0, comp_limit=0.9)[0])
        self.assertGreater(empty_bins, 0)
        self.assertAlmostEqual(np.mean(limits), TRUE_LIMIT_90, delta=0.4)
