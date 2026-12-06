"""Extract the postage stamp of one object from SExtractor's object and segmentation images."""

import sys
import sltools
import astropy.io.fits as fits
import sltools.image.imcp as imcp

from optparse import OptionParser

def getimage(path):
    try:
        hdulist = fits.open(path, memmap = True)
    except IOError as e:
        sys.stderr.write(str(e) + '\n')
        sys.exit(1)

    return hdulist[0].data, hdulist[0].header


def main():
    usage = "%prog [-o output] objects segmentation object-id"
    parser = OptionParser(usage = usage)
    parser.add_option('-o', dest = 'output', help = "Output filename")
    (opts, args) = parser.parse_args()

    if len(args) < 3:
        parser.print_help()
        sys.exit(1)

    obj, hdr = getimage(args[0])
    seg, hdr = getimage(args[1])
    id = int(args[2])

    pstamp, hdr = imcp.segstamp(seg, id, hdr = hdr, objimg = obj)

    outfile = opts.output or ('ps-%d.fits' % id)
    fits.writeto(outfile, pstamp, hdr)

    print('Output file: %s' % outfile)


if __name__ == "__main__":
    main()
