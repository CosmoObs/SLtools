"""Convert between celestial coordinates in degrees and one-based FITS pixels."""

from astropy.io.fits import Header
from astropy.wcs import WCS


def radec2xy(hdr: Header, ra: float, dec: float) -> tuple[float, float]:
    """Return the FITS (x, y) pixel for the given (RA, Dec) in degrees.

    Args:
        hdr: FITS header with a celestial WCS.
        ra: Right ascension in degrees.
        dec: Declination in degrees.

    Returns:
        Tuple ``(x, y)`` in FITS pixel coordinates, whose first pixel is 1.
    """
    x, y = WCS(hdr).wcs_world2pix([[ra, dec]], 1)[0]
    return x, y


def xy2radec(hdr: Header, x: float, y: float) -> tuple[float, float]:
    """Return (RA, Dec) in degrees for a one-based FITS pixel.

    Args:
        hdr: FITS header with a celestial WCS.
        x: Column in FITS pixel coordinates, whose first pixel is 1.
        y: Row in FITS pixel coordinates, whose first pixel is 1.

    Returns:
        Tuple ``(ra, dec)`` in degrees.
    """
    ra, dec = WCS(hdr).wcs_pix2world([[x, y]], 1)[0]
    return ra, dec
