#!/usr/bin/env python3
"""Write a masked primary FITS image to standard output."""

import argparse
import sys

from astropy.io import fits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", help="Source FITS image")
    parser.add_argument("mask", help="FITS mask, nonzero pixels select the source pixels to replace")
    parser.add_argument("value", type=float, help="Replacement pixel value")
    args = parser.parse_args()

    try:
        with fits.open(args.src, memmap=False) as src, fits.open(args.mask, memmap=False) as mask:
            image = src[0].data
            selection = mask[0].data
            if image is None or selection is None:
                parser.exit(1, "error: the primary HDUs must contain images\n")
            if selection.shape != image.shape:
                parser.exit(1, "error: mask dimensions different than source dimensions\n")
            image[selection != 0] = args.value
            src[0].writeto(sys.stdout.buffer, checksum=True)
    except OSError as error:
        parser.exit(1, f"error: {error}\n")


if __name__ == "__main__":
    main()
