"""Convert between celestial coordinates in degrees and one-based FITS pixels."""

from astropy.wcs import WCS


def radec2xy(hdr, ra, dec):
    """Return the FITS (x, y) pixel for the given (RA, Dec) in degrees."""
    x, y = WCS(hdr).wcs_world2pix([[ra, dec]], 1)[0]
    return x, y


def xy2radec(hdr, x, y):
    """Return (RA, Dec) in degrees for a one-based FITS pixel."""
    ra, dec = WCS(hdr).wcs_pix2world([[x, y]], 1)[0]
    return ra, dec
