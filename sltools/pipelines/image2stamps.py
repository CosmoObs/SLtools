#!/usr/bin/env python

import sys;
import os;

import re;
import string;
import numpy as np;
import astropy.io.fits as pyfits;

import sltools;
from sltools.io import *;
from sltools.image import sextractor,imcp;
from sltools.string import *;
from sltools.catalog import fits_data as fts;
from sltools.image import segmentation_ids as segobjs;
from sltools.io import config_parser as cp;
from sltools.string import regexp;
from sltools.catalog import ascii_data as asc;
import shutil

#!/usr/bin/env python

"""Program to automate SExtractor run and produce objects postamps

The following functions run SExtractor on given image and create poststamps of identified objects.

'readout_objs' creates poststamps of every identified object on given image.
dic = readout_objs( fits_image [,...] )

'pickout_obj' outputs just one poststamp, the one matching given (x,y) cordinates.
dic = pickout_obj( fits_image, xo, yo [,...] )

The output (dic) is a dictionary with 'IDs', 'headers', 'images' keys, that point to corresponding
list of object IDs (given by SE), header instances and image arrays, respectively.

* If something gets wrong during the execution, 'False' or 'None' wil be raised from the function(s)
"""

##@package objsshot
#
# Objects in given image are identified using SExtractor and poststamps
#are created for each of the (segmented) objects.
#
# Executable: YES
#
# To run the code, just type:
#
# > python objsshot.py 
#
# Use "--help" for a list of program options


#---------------------------------------------------------------------------------------------------

# ---

def _valid_line(wort):

    wort.rstrip("\n");
    wort = re.sub("^\\s*","",wort);
    wort = re.sub("\\s+"," ",wort);
    wort = re.sub("#.*","",wort);

    return ( not (bool(re.search("^$",wort))  or  bool(re.search("^#",wort))) );

# ---

def _check_config(cfg_file):
    """Check if given config file has the necessary structure.

    In particular, if checking fails, a fixing procedure based on
    Sextractor config file (default.sex) design.
    """

    fp = open(cfg_file, 'r');

    file = list(filter( _valid_line, fp.readlines() ));

    for line in file:

        if ( re.search("\\[.*\\]",line) ) :
            continue;

        if not ( bool(re.search("=",line))  or  bool(re.search(":",line)) ) :
            return (False);

        if not ( len(line.split(sep="=")) >= 2  or  len(line.split(sep=":")) >= 2 ) :
            return (False);

    fp.close();


    return (True);

# ---

def _file_2_arrays(fits_image, use_header, params, args, preset):
    """SExtract the Image and read the outputs to arrays."""

    out = sextractor.run_segobj(fits_image, params, args, preset=preset);

    if (out == False):
        print("Error: Sextractor raised and error coded during segmentation. Finishing run.", file=sys.stderr)
        return (False);

    objimg = pyfits.getdata( out['OBJECTS'] );
    segimg = pyfits.getdata( out['SEGMENTATION'] );
    tbhdu = pyfits.open(out['CATALOG'])[1];

    if (use_header):
        header = pyfits.getheader( fits_image );
    else:
        header = None;


    return (objimg, segimg, header, tbhdu);

# ---

# =======================================================================================
def _with_number(params):
    """Copy of 'params' with NUMBER, which the stamps need."""
    params = list(params);
    if 'NUMBER' not in params:
        params.append('NUMBER');
    return params;


def _stamps(segimg, objimg, header, objIDs, increase):
    """Stamp of each object in 'objIDs', with only that object's pixels."""
    objs = [];
    hdrs = [];
    for _id in objIDs:
        stamp, hdr = imcp.segstamp(segimg, int(_id), objimg=objimg, hdr=header,
                                   increase=increase, relative_increase=True);
        objs.append(stamp);
        hdrs.append(hdr);
    return objs, hdrs;


def readout_objs(filename, params=[], args={}, use_header=True, increase=0, preset=''):
    """
    Function to run SExtractor for objects identification and creates poststamp images.
    
    The function receives a FITS image filename and optionally some other arguments.
    The output are the identified object image arrays, headers and IDs from segmentation step.
    SExtractor's command-line arguments can be passed through a dictionary [args]
    {
    'key_argument' : 'value_option',
    ...
    }
    , and features to output (See SE's default.param file) at catalog through a list [params].
    
    To have borders around the identified object use [increase] to define the size of them.
    The output image will have "increase" times the extracted object size.
    (Notice that 0 < increase < 1 is possible and will return a poststamp with part of the object)
    
    Preset SE's configuration parameters, for different telescope images, are available. The [preset]
    parameters are chosen to be *good* parameters for those instruments: 'HST','DC4','DC5','CFHT'
    Notice that this preset choices do not disable other parameters.
    
    The flag [use_header]  gives the option to use or not the header instance information.
    
    Input:
     - fits_image  <str> : FITs image filename
     - params <list str> : list of parameters to output on sextractor catalogue
     - args        <dic> : dictionary with sextractor command-line arguments
     - use_header <bool> : Whether or not to use (and update) header info
     - increase  <float> : multiplicative factor for poststamp sizing
     - preset      <str> : HST, DC4, DC5, CFHT
    
    Output:
     - <dic> : dictionary structure with the keys 'objIDs', 'images' and 'headers'.
               Each of them is a list with corresponding information.
    
    """

    fits_image = filename;

    params = _with_number(params);

    # Deal with fits files and SExtracting the image..
    out = _file_2_arrays(fits_image, use_header, params, args, preset);

    if not out:
        print("Error: An error occured while running SE and extracting FITS files.", file=sys.stderr);
        return (False);

    objimg, segimg, header, cat = out[0], out[1], out[2], out[3];

    
    # Open "segmentation" output catalog from SE. Notice that object IDs are supposed to lie on 1st column..
    # -
    # ASCII:
    #    try:
    #        objIDs = list( cat[:,0].astype(np.int32) );
    #    except:
    #        objIDs = list( cat.astype(np.int32) );
    # -
    # FITS:
    objIDs = cat.data.field('NUMBER');

    if ( len(objIDs) == 0 ):
        print("No objects were identified on given image.", file=sys.stdout);
        return (None);


    ## objects_IDfy return a list of arrays; result from the objIDs objects located in seg image merged with obj image.
    # So, each object in objIDs is returned (also inside a/the list) as array with their corresponding pixels..
    #
    objs, hdrs = _stamps(segimg, objimg, header, objIDs, increase);


    return ({'IDs' : objIDs, 'images' : objs, 'headers' : hdrs});


# ==============================================================================================
def pickout_obj(fits_image, xo, yo, params=[], args={}, use_header=True, increase=0, preset=''):
    """
    Function to run SExtractor for objects segmentation and poststamp creation of a given image.
    A reference (e.g, a object centroid) point is expected.
    
    The function receives a FITS image and a pair of coordinates [xo,yo] matching a object.
    The output is the matching object image array, header and ID from segmentation step.
    SExtractor's command-line arguments can be passed through a dictionary [args]
    {
    'key_argument' : 'value_option',
    ...
    }
    , and features to output (See SE's default.param file) at catalog through a list [params].
    
    To have borders around the identified object use [increase] to define the size of them.
    The output image will have "increase" times the extracted object size.
    (Notice that 0 < increase < 1 is possible and will return a poststamp with part of the object)
    
    Preset SE's configuration parameters, for different telescope images, are available. The [preset]
    parameters are chosen to be *good* parameters for those instruments: 'HST','DC4','DC5','CFHT'
    Notice that this preset choices do not disable other parameters.
    
    The flag [use_header]  gives the option to use or not the header instance information.
    
    Input:
     - fits_image  <str> : FITs image filename
     - xo          <int> : X object position in pixels
     - yo          <int> : Y object position in pixels
     - params <list str> : list of parameters to output on sextractor catalogue
     - args        <dic> : dictionary with sextractor command-line arguments
     - use_header <bool> : Whether or not to use (and update) header info
     - increase  <float> : multiplicative factor for poststamp sizing
     - preset      <str> : HST, DC4, DC5, CFHT
    
    Output:
     - <dic> : dictionary structure with the keys 'objIDs', 'images' and 'headers'.
               Each of them is a list with corresponding information.
    
    """

    params = _with_number(params);

    # Deal with fits files and SExtracting the image..
    out = _file_2_arrays(fits_image, use_header, params, args, preset);

    if not out:
        print("Error: An error occured while running SE and extracting FITS files.", file=sys.stderr);
        return (False);

    objimg, segimg, header, cat = out[0], out[1], out[2], out[3];


    # Is there an identified object on given (xo,yo) point?..
    objid = segobjs.centroid2id(segimg,(xo,yo));
    if ( objid != 0 ):
        pass;
    else:
        print("No objects were identified on given (line=%s,column=%s) position." % (yo,xo), file=sys.stdout);
        return (None);


    ## objects_IDfy return a list of arrays; result from the objIDs objects located in seg image merged with obj image.
    # So, each object in objIDs is returned (also inside a/the list) as array with their corresponding pixels..
    #
    objs, hdrs = _stamps(segimg, objimg, header, [objid], increase);
    #objout = objs[0];
    #hdrout = hdrs[0];


    return ({'IDs' : [objid], 'images' : objs, 'headers' : hdrs});

# ---

def run(filename, centroids=[], objIDs=[], params=[], args={}, preset='', use_header=True, increase=0):
    """Segment 'filename' with SExtractor and return stamps of the chosen objects.

    The objects are those at 'centroids' (x, y), or those in 'objIDs', or all
    objects in the catalog. Returns the same dictionary as readout_objs; an ID
    of 0 (no object at the centroid) gets None as image and header.
    """
    out = _file_2_arrays(filename, use_header, _with_number(params), args, preset);
    if not out:
        print("Error: SE's run raised an error. Finishing this thing...", file=sys.stderr);
        return (False);
    objimg, segimg, header, tbhdu = out;

    if len(centroids):
        objIDs = [ segobjs.centroid2id(segimg,o_o) for o_o in centroids ];

    if len(objIDs) == 0:
        objIDs = tbhdu.data.field('NUMBER');

    if len(objIDs) == 0:
        print("Nothing to be done. No objects were identified neither points(& IDs) were given.", file=sys.stdout);
        return (None);

    objs = [];
    hdrs = [];
    for _id in objIDs:
        if not _id:
            objs.append(None);
            hdrs.append(None);
            continue;
        _otmp, _htmp = _stamps(segimg, objimg, header, [_id], increase);
        objs.extend(_otmp);
        hdrs.extend(_htmp);

    return {'IDs' : objIDs, 'images' : objs, 'headers' : hdrs};


# \cond
# =======================================================================================================

if __name__ == "__main__" :

    import optparse;
    from optparse import OptionParser;

    # Read input options..
    usage="Usage:  %prog [options] <objects_image.fits>";
    parser = OptionParser(usage=usage);

    parser.add_option('-p',
                      dest='params', default='default.param',
                      help="File with parameters to output (SE's default.param)");
    parser.add_option('-c',
                      dest='config', default=None,
                      help="Config file for (S)extraction");
    parser.add_option('-o',
                      dest='file_name', default='pstamp_',
                      help="Name component for output images, before '#id.fits'");
    parser.add_option('--increase',
                      dest='incr', default=0,
                      help="Multiplicative factor (relative to object size) for image border");
    parser.add_option('--no-header', action='store_false',
                      dest='use_header', default=True,
                      help="Do not use existing image header.");
    parser.add_option('--xo',
                      dest='xo', default=None,
                      help="Postion (X) to search for an identified object");
    parser.add_option('--yo',
                      dest='yo', default=None,
                      help="Postion (Y) to search for an identified object");
    parser.add_option('--preset',
                      dest='preset', default='',
                      help="DC4/DC5/HST/CFHT");
    parser.add_option('--outdir',
                      dest='dir_name', default='out_objsshot',
                      help="Directory name to put output images");

    (opts,args) = parser.parse_args();

    # SExtractor pode estar instalado como 'sex' ou 'source-extractor'.
    if not shutil.which( sextractor.executable() ):
        print("Error: SExtractor ('sex' or 'source-extractor') not found in PATH.", file=sys.stderr);
        sys.exit(2);

    if ( len(args) != 1 ):
        parser.error("Wrong number of arguments. Try option '--help' for usage and help messages.");

    # A execução muda para 'dir_name'; o caminho da imagem precisa ser absoluto.
    fits_image = os.path.abspath( args[0] );
    configfile = opts.config;
    paramsfile = opts.params;
    use_header = opts.use_header;
    increase   = opts.incr;
    # --xo e --yo vêm juntos; 0 é uma posição válida.
    if (opts.xo is None) != (opts.yo is None):
        parser.error("Give both --xo and --yo, or none of them.");
    pick = opts.xo is not None;
    if pick:
        xc = int(float(opts.xo));
        yc = int(float(opts.yo));
    dir_name   = opts.dir_name;
    out_name   = opts.file_name;
    instrument = opts.preset;


    # Check if config file and then ewad it..
    #
    if ( configfile != None ):

        # Check if config file is valid:
        #
        stat = _check_config(configfile)
        if not (stat):
            print("\nError: Given config file, %s, seems not to be a valid one." % (configfile), file=sys.stderr);
            print("        Check if it has a [default] section and valid <key : value> lines.\n", file=sys.stderr);
            sys.exit(2);

        # Try to read it:
        #
        try:
            config = cp.read_ini(configfile, 'default');
            if ( config.get('default', {}) == {} ):
                raise ValueError;
            # configparser devolve as chaves em minúsculas; o SExtractor usa maiúsculas.
            config = {'default' : {key.upper(): value for key, value in config['default'].items()}};
        except:
            print("Error: Check your config file. Remember to place SE's options below [default] section.", file=sys.stderr);
            sys.exit(2);

    else:
        config = {'default' : {}};


    # Read parameters from given file..
    #
    try:
        params = open( paramsfile ).readlines();
        params = regexp.line_filter( params, comments="#" );
    except:
        print("Error: No SE's parameters file (.param). Use -p option to pass the filename.", file=sys.stderr);
        sys.exit(1);

    # ===================================================================================


    # OK.. Now lets run the objects identification procedure..
    # I'll first create a directory to put the output images in there
    #
    os.makedirs( dir_name, exist_ok=True );

    owd = os.getcwd()+"/";
    os.chdir( dir_name );


    # Run ObjSShot main function. It passes fits filename and read params and config settings.
    # The output is a list of image arrays (numpy) with identified objects on them.
    #
    if pick:
        outdic = pickout_obj( fits_image, xo=xc, yo=yc, params=params, args=config['default'], use_header=use_header, increase=float(increase), preset=instrument );
    else:
        outdic = readout_objs( fits_image, params, config['default'], use_header=use_header, increase=float(increase), preset=instrument );

    if ( outdic == False ):
        print("Finished.", file=sys.stderr);
        sys.exit(1);
    if ( outdic == None ):
        print("Finished.", file=sys.stdout);
        sys.exit(0);

    objIDs = outdic['IDs'];
    objs_list = outdic['images'];
    hdrs_list = outdic['headers'];


    # And for each object array in list, write down their pixels ;-)
    #
    for i in range( len(objIDs) ):

        print("Writing object (id:) %s image..." % (objIDs[i]), file=sys.stdout);
        outname = out_name+"%04d.fits" % (objIDs[i]);
        pyfits.writeto( outname, objs_list[i], hdrs_list[i], overwrite=True );


    print("Done.", file=sys.stdout);
    os.chdir( owd );
    sys.exit(0);

# \endcond
