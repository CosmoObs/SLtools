import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from sltools.coordinate.wcs_conversion import xy2radec
from sltools.image.imcp import cutout, segstamp


def image_with_wcs(ny=60, nx=80):
    data = np.arange(ny * nx, dtype="f4").reshape(ny, nx)
    header = fits.Header({
        "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": 150.0, "CRVAL2": 2.0,
        "CRPIX1": 40.0, "CRPIX2": 30.0, "CDELT1": -1e-4, "CDELT2": 1e-4,
        "CUNIT1": "deg", "CUNIT2": "deg",
    })
    # Como num arquivo lido do disco, o cabeçalho inclui NAXIS1 e NAXIS2.
    return data, fits.PrimaryHDU(data, header).header


class Cutout(unittest.TestCase):
    def test_pixel_center_on_non_square_image(self):
        data, header = image_with_wcs()
        # Centro em (x=70, y=20), índices 0-based: as colunas 65..75 existem (nx = 80).
        stamp, _ = cutout(data, header.copy(), xc=70, yc=20, x_size=11, y_size=7)
        np.testing.assert_array_equal(stamp, data[17:24, 65:76])

    def test_default_center_uses_columns_for_x(self):
        data, header = image_with_wcs()
        stamp, _ = cutout(data, header.copy(), x_size=10, y_size=6)
        np.testing.assert_array_equal(stamp, data[27:33, 35:45])

    def test_header_wcs_follows_the_cutout(self):
        data, header = image_with_wcs()
        stamp, new_header = cutout(data, header.copy(), xc=70, yc=20, x_size=11, y_size=7)
        original, shifted = WCS(header), WCS(new_header)
        # O pixel (0, 0) do recorte é o pixel (65, 17) da imagem original.
        np.testing.assert_allclose(shifted.wcs_pix2world([[0, 0]], 0),
                                   original.wcs_pix2world([[65, 17]], 0))
        self.assertEqual(header["CRPIX1"], 40.0)

    def test_degrees_center_matches_pixel_center(self):
        data, header = image_with_wcs()
        ra, dec = xy2radec(header, 71, 21)  # pixel FITS 1-based = índice (70, 20)
        by_sky, _ = cutout(data, header.copy(), coord_unit="degrees", xc=ra, yc=dec,
                           x_size=11, y_size=7)
        by_pixel, _ = cutout(data, header.copy(), xc=70, yc=20, x_size=11, y_size=7)
        np.testing.assert_array_equal(by_sky, by_pixel)

    def test_full_size_cutout_on_non_square_image(self):
        data, header = image_with_wcs()
        stamp, _ = cutout(data, header.copy(), x_size=80, y_size=60)
        np.testing.assert_array_equal(stamp, data)

    def test_full_size_cutout_keeps_the_requested_center(self):
        data, _ = image_with_wcs(8, 10)
        stamp, _ = cutout(data, xc=2, yc=3, x_size=10, y_size=8)
        self.assertEqual(stamp[4, 5], data[3, 2])
        np.testing.assert_array_equal(stamp[1:, 3:], data[:7, :7])
        self.assertFalse(stamp[0].any())

    def test_origin_is_an_explicit_center(self):
        data, _ = image_with_wcs(8, 10)
        stamp, _ = cutout(data, xc=0, yc=0, x_size=3, y_size=3)
        np.testing.assert_array_equal(stamp, [[0, 0, 0], [0, data[0, 0], data[0, 1]],
                                              [0, data[1, 0], data[1, 1]]])

    def test_full_size_cutout_applies_the_mask(self):
        data, _ = image_with_wcs(10, 10)
        mask = np.where(data < 5)
        stamp, _ = cutout(data, x_size=10, y_size=10, mask=mask)
        np.testing.assert_array_equal(stamp, np.where(data < 5, data, 0))


def two_objects(ny=40, nx=40):
    """Segmentação e imagem de objetos com dois objetos de fluxos diferentes."""
    seg = np.zeros((ny, nx), dtype="i4")
    obj = np.zeros((ny, nx), dtype="f4")
    seg[5:9, 5:9], obj[5:9, 5:9] = 1, 7.0
    seg[25:30, 25:30], obj[25:30, 25:30] = 2, 9.0
    return seg, obj


class Segstamp(unittest.TestCase):
    def test_object_box_as_large_as_the_image_keeps_only_the_object(self):
        seg, obj = two_objects(10, 10)
        seg[:] = 0
        seg[0, :] = seg[:, 0] = seg[-1, :] = seg[:, -1] = 1  # caixa do objeto 1 = imagem
        seg[4:6, 4:6] = 2
        obj[:] = 1.0
        stamp, _ = segstamp(seg, 1, objimg=obj)
        np.testing.assert_array_equal(stamp, (seg == 1).astype("f4"))

    def test_object_on_the_first_column(self):
        seg, obj = two_objects()
        seg[10:15, 0], obj[10:15, 0] = 3, 5.0
        stamp, _ = segstamp(seg, 3, objimg=obj)
        self.assertEqual(stamp.sum(), 25.0)

    def test_single_pixel_object_in_the_corner(self):
        seg, obj = two_objects()
        seg[0, 0], obj[0, 0] = 3, 5.0
        stamp, _ = segstamp(seg, 3, objimg=obj)
        np.testing.assert_array_equal(stamp, [[5.0]])

    def test_without_object_image_uses_the_segmentation(self):
        seg, _ = two_objects()
        stamp, _ = segstamp(seg, 2)
        np.testing.assert_array_equal(stamp, np.full((5, 5), 2))

    def test_zero_object_image_is_used(self):
        seg, obj = two_objects()
        stamp, _ = segstamp(seg, 2, objimg=np.zeros_like(obj))
        np.testing.assert_array_equal(stamp, np.zeros((5, 5)))


class ImcpCommand(unittest.TestCase):
    def run_imcp(self, tmp, *args):
        result = subprocess.run([sys.executable, "-m", "sltools.cli.imcp", *args],
                                cwd=tmp, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_stamps_of_several_objects(self):
        seg, obj = two_objects()
        with tempfile.TemporaryDirectory() as tmp:
            fits.writeto(Path(tmp) / "obj.fits", obj)
            fits.writeto(Path(tmp) / "seg.fits", seg)
            self.run_imcp(tmp, "obj.fits", "--segimg", "seg.fits", "--objIDs", "1,2")
            self.assertEqual(fits.getdata(Path(tmp) / "pstamp_1.fits").sum(), 16 * 7.0)
            self.assertEqual(fits.getdata(Path(tmp) / "pstamp_2.fits").sum(), 25 * 9.0)

    def test_increase_enlarges_the_stamp(self):
        seg, obj = two_objects()
        with tempfile.TemporaryDirectory() as tmp:
            fits.writeto(Path(tmp) / "obj.fits", obj)
            fits.writeto(Path(tmp) / "seg.fits", seg)
            self.run_imcp(tmp, "obj.fits", "--segimg", "seg.fits", "--objIDs", "2",
                          "--increase", "3")
            stamp = fits.getdata(Path(tmp) / "pstamp_2.fits")
            self.assertEqual(stamp.shape, (11, 11))
            self.assertEqual(stamp.sum(), 25 * 9.0)


class DS9Stamps(unittest.TestCase):
    def run_ds92stamps(self, tmp, *args):
        return subprocess.run([sys.executable, "-m", "sltools.pipelines.ds92stamps", *args],
                              cwd=tmp, capture_output=True, text=True)

    def write_images(self, tmp):
        seg, obj = two_objects()
        fits.writeto(Path(tmp) / "obj.fits", obj)
        fits.writeto(Path(tmp) / "seg.fits", seg)
        return seg, obj

    def test_table_columns_keep_their_types(self):
        from sltools.catalog.ascii_data import write_ds9cat

        seg, obj = two_objects()
        seg[seg == 2] = 16777217  # não cabe num float32
        with tempfile.TemporaryDirectory() as tmp:
            fits.writeto(Path(tmp) / "obj.fits", obj)
            fits.writeto(Path(tmp) / "seg.fits", seg)
            write_ds9cat(x=[8, 28.5], y=[8, 28], outputfile=str(Path(tmp) / "obj.reg"))
            result = self.run_ds92stamps(tmp, "-s", "seg.fits", "obj.reg", "obj.fits")
            self.assertEqual(result.returncode, 0, result.stderr)
            with fits.open(Path(tmp) / "regtable_obj.fit") as hdus:
                columns = hdus[1].columns
                table = hdus[1].data
                formats = {name: columns[name].format for name in ("X", "Y", "ID", "SEGMENTED")}
                ids = list(table["ID"])
                xs = list(table["X"])
        self.assertEqual(formats, {"X": "D", "Y": "K", "ID": "J", "SEGMENTED": "L"})
        self.assertEqual(ids, [1, 16777217])
        self.assertEqual(xs, [8, 28.5])

    def test_absolute_region_path(self):
        from sltools.catalog.ascii_data import write_ds9cat

        with tempfile.TemporaryDirectory() as tmp:
            self.write_images(tmp)
            region = Path(tmp) / "obj.reg"
            write_ds9cat(x=[8], y=[8], outputfile=str(region))
            result = self.run_ds92stamps(tmp, "-t", "csv", str(region), "obj.fits")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue((Path(tmp) / "regtable_obj.csv").exists())

    def test_rejects_regions_in_sky_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.write_images(tmp)
            (Path(tmp) / "obj.reg").write_text("fk5\ncircle(150.001,2.001,1\")\n")
            result = self.run_ds92stamps(tmp, "obj.reg", "obj.fits")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("fk5", result.stderr)
            self.assertEqual(list(Path(tmp).glob("pstamp_*")), [])

    def test_rejects_regions_outside_the_image(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.write_images(tmp)
            (Path(tmp) / "obj.reg").write_text("image\ncircle(0,20,3)\n")
            result = self.run_ds92stamps(tmp, "-s", "seg.fits", "obj.reg", "obj.fits")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("outside", result.stderr)
            self.assertEqual(list(Path(tmp).glob("pstamp_*")), [])

    def test_stamps_centered_on_the_regions(self):
        from sltools.catalog.ascii_data import write_ds9cat

        seg, obj = two_objects()
        obj += np.arange(obj.size, dtype="f4").reshape(obj.shape)  # pixels distintos
        with tempfile.TemporaryDirectory() as tmp:
            fits.writeto(Path(tmp) / "obj.fits", obj)
            fits.writeto(Path(tmp) / "seg.fits", seg)
            # Regiões DS9 em pixels FITS (origem 1): centros dos objetos 1 e 2 e um ponto vazio.
            write_ds9cat(x=[8, 28, 16], y=[8, 28, 36], outputfile=str(Path(tmp) / "obj.reg"))
            result = subprocess.run([sys.executable, "-m", "sltools.pipelines.ds92stamps",
                                     "-s", "seg.fits", "--shape", "5,3", "obj.reg", "obj.fits"],
                                    cwd=tmp, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            for i, (objid, x, y) in enumerate([(1, 7, 7), (2, 27, 27), (0, 15, 35)]):
                stamp = fits.getdata(Path(tmp) / f"pstamp_{i}_id_{objid}.fits")
                np.testing.assert_array_equal(stamp, obj[y - 1:y + 2, x - 2:x + 3])
            table = fits.getdata(Path(tmp) / "regtable_obj.fit", 1)
            self.assertEqual(list(table["id"]), [1, 2, 0])
            self.assertEqual(list(table["segmented"]), [True, True, False])


if __name__ == "__main__":
    unittest.main()
