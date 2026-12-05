import unittest

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from sltools.coordinate.wcs_conversion import xy2radec
from sltools.image.imcp import cutout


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


if __name__ == "__main__":
    unittest.main()
