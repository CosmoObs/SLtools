#!/usr/bin/env python
import sys;

"""Module to segment and filter a list of positions on given image file"""

##@ eyescan

import astropy.io.fits as pyfits;
import numpy as np;
from numpy import asarray;
import logging;
import os;
import re;

import sltools;
from sltools.catalog import ascii_data as asc;
from sltools.catalog import fits_data as fts;
from sltools.image import imcp;
from sltools.image import segmentation_ids as segobjs;
from sltools.image import sextractor;
from sltools.catalog import table_matching as tbmtch;

# ---

def whole_image(X,Y,imagefile,PARAMS,preset,args={}):
    """
    Segment the whole image and keep only the objects under the (X,Y) points

    (X,Y) are array indices (origin 0). Returns the objects image with only
    the selected objects, their (renumbered) catalog entries and, for each
    point, the ID of the object under it (0 if none) in the segmentation.
    """

    centroids = list(zip(X,Y));
    if len(centroids) == 0:
        logging.warning("No objects in given (X,Y lists). Finishing.");
        return False;

    # Run Sextractor over the whole image:
    _Dsex = sextractor.run_segobj(imagefile,PARAMS,args=args,preset=preset);
    segimg = pyfits.getdata(_Dsex['SEGMENTATION']);
    objimg = pyfits.getdata(_Dsex['OBJECTS']);

    pointIDs = [ segobjs.centroid2id(segimg,o_o) for o_o in centroids ];
    objIDs = sorted(set(pointIDs)-set([0]));

    # Take only the objects of interest...
    # from image:
    selobjimg = np.where(np.isin(segimg,objIDs),objimg,0);
    del segimg,objimg;
    # and catalog:
    cathdu = pyfits.open(_Dsex['CATALOG'])[1];
    selobjhdu = fts.select_entries(cathdu,'NUMBER',objIDs);
    del cathdu;

    # Re-identify each object:
    for i in range(len(objIDs)):
        selobjhdu.data.field('NUMBER')[i] = i;
    
    return (selobjimg,selobjhdu,pointIDs);


# ---

def _paste(groundimg, stamp, xc, yc):
    """
    Copy the non-null pixels of 'stamp' into 'groundimg', with the stamp
    center at index (xc, yc), as imcp.cutout placed it; parts of the
    stamp outside 'groundimg' are dropped.
    """
    ny, nx = stamp.shape;
    x0 = xc - nx//2;
    y0 = yc - ny//2;
    gx0, gx1 = max(0, x0), min(groundimg.shape[1], x0 + nx);
    gy0, gy1 = max(0, y0), min(groundimg.shape[0], y0 + ny);
    if gx1 <= gx0 or gy1 <= gy0:
        return;
    piece = stamp[gy0-y0:gy1-y0, gx0-x0:gx1-x0];
    target = groundimg[gy0:gy1, gx0:gx1];
    target[piece != 0] = piece[piece != 0];

# ---

def _filenames_table(filenames):
    """Table with a FILENAME column, empty if 'filenames' is empty."""
    width = max([1] + [ len(f) for f in filenames ]);
    column = pyfits.Column(name='FILENAME', format='%dA' % width,
                           array=np.array(filenames, dtype='U%d' % width));
    return pyfits.BinTableHDU.from_columns([column]);

# ---

OUTPUTS = ('Whole_image.fit', 'Whole_image.fits', 'Stamps_compose.fit', 'Stamps_compose.fits');

def run(regionfile, imagefile, args={}, preset='HST_Arcs', shape=(100,100)):# , tablefile="objectsTb"):# ,stampsfile="pstamp_"):
    """
    Runs the pipeline for postamps creation and segmented
    
    run( regionfile, imagefile [,...] )
    
    For each point listed inside DS9 'regionfile', considered object 
    centroids in 'imagefile', a snapshot and object segmentation are 
    done; shape and rootname (suffixed by "objID", fits extension) 
    are passed through 'shape' and 'stampsfile', resp.
    
    Sextractor config parameters can be passed using 'args'. So far, 
    catalog output parameters are hardcoded.
    Use 'preset' for optimized settings. See sltools.image.sextractor
    for more info.
    
    Input:
     - regionfile : str
        DS9 region file
     - imagefile : str
        FITS filename
     - args : {'option':'value',}
        Sextractor config params
     - preset : str
        See sltools.image.sextractor
     - shape : (int,int)
        Object cutouts shape (pixels,pixels)
     - tablefile : str
        FITS table output filename
     - stampsfile : str
        Output file rootnames
    
    Output:
     - None. Writes, in the current directory, 'Whole_image.fits' and
       'Whole_image.fit' (objects under the points, segmented on the whole
       image, and their catalog) and 'Stamps_compose.fits' and
       'Stamps_compose.fit' (the same, segmented on each poststamp). Points
       on an object already processed are skipped, so both catalogs have
       one row per object. Raises ValueError if a region is not in image
       pixels or has its center outside the image.
    
    ---
    """
    
    # Sextractor Params:
    PARAMS=['NUMBER','ELONGATION','ELLIPTICITY','ISOAREA_IMAGE','A_IMAGE','B_IMAGE','THETA_IMAGE','X_IMAGE','Y_IMAGE','X2_IMAGE','Y2_IMAGE','XY_IMAGE']

    # Object's centroid will be placed over postamp's central point
    x_i = shape[0]//2;
    y_i = shape[1]//2;

    _tbList = [];
    _flList = [];
    _imList = [];

    # Read DS9 regionfile and input imagefile..
    #
    D_in = asc.read_ds9cat(regionfile);
    img,hdr = pyfits.getdata(imagefile,header=True);
    # Regiões DS9 usam pixels FITS (origem 1); os arrays, índices de origem 0.
    # Regiões fora da imagem ou em coordenadas do céu levantam ValueError,
    # antes de qualquer arquivo ser apagado ou gravado.
    centroids = asc.ds9_image_positions(D_in, img.shape, hdr);

    # Resultados de uma execução anterior não podem sobrar se esta terminar antes.
    for name in OUTPUTS:
        if os.path.exists(name):
            os.remove(name);
    if not centroids:
        logging.warning("No regions in %s. Finishing.", regionfile);
        return;
    X,Y = zip(*centroids);

    ####################################################################
    # Segment the whole image at once
    # Needs:
    # X , Y , image(FITS) filename and Sextractor arguments/inputs
    selobjimg_W,selobjhdu_W,wholeIDs = whole_image(X,Y,imagefile,PARAMS,preset,args);
    selobjhdu_W.writeto('Whole_image.fit',overwrite=True);
    pyfits.writeto('Whole_image.fits',selobjimg_W,overwrite=True);
    ####################################################################

    logging.debug("Centroids: %s",centroids);

    rootname = re.sub(".fits","",imagefile);

    # For each centroid, do:
    #
    xy = [];
    seen = set();
    for i,(o_o,wholeID) in enumerate(zip(centroids,wholeIDs)):
        # Regiões sobre o mesmo objeto do campo inteiro geram um só selo,
        # como no catálogo do campo inteiro.
        if wholeID and wholeID in seen:
            logging.info("Point %s: object %s already processed, skipping.",i,wholeID);
            continue;
        seen.add(wholeID);
        logging.info("Process %s, point: %s",i,o_o);
        
        # Take a snapshot
        #
        _obj,_hdr = imcp.cutout( img, hdr, xc=o_o[0], yc=o_o[1], x_size=shape[0], y_size=shape[1] );
        file_i = rootname+"_ps"+str(i)+".fits";
        pyfits.writeto(file_i,_obj,_hdr,overwrite=True);
        del _obj,_hdr;
        
        logging.info("Poststamp %s created",file_i);
        
        # Run Sextractor over newly created sanpshot..
        #
        _Dsex = sextractor.run_segobj(file_i, PARAMS,args=args,preset=preset);   ### SEXTRACTOR CALL
        segimg = pyfits.getdata(_Dsex['SEGMENTATION']);
        objimg = pyfits.getdata(_Dsex['OBJECTS']);
        cathdu = pyfits.open(_Dsex['CATALOG'])[1];
        
        objID = segimg[y_i,x_i];
        
        if not objID:
            continue;
            
        logging.info("ObjectID: %s being readout",objID);

        _tbList.append(fts.select_entries(cathdu,'NUMBER',objID));
        _flList.append(file_i);
        _imList.append(np.where(segimg==objID,objimg,0));
        xy.append(o_o);

    # Compose the output image with the objects segmented on each stamp.
    # Float, as the SExtractor objects images, whatever the input type.
    #
    selobjimg_S = np.zeros(img.shape,dtype=np.float32);
    for stamp,o_o in zip(_imList,xy):
        _paste(selobjimg_S,stamp,o_o[0],o_o[1]);

    # and the output table, empty (with the same columns) if no stamp
    # has an object at its center.
    #
    if _tbList:
        selobjhdu_S = _tbList[0];
        for i in range(1,len(_tbList)):
            selobjhdu_S = fts.extend_tbHDU(selobjhdu_S,_tbList[i]);
    else:
        logging.warning("No object found at the center of the poststamps.");
        selobjhdu_S = fts.select_rows(cathdu,[]);

    # Write down the FITS catalog..
    #
    selobjhdu_S = fts.merge_tbHDU(selobjhdu_S,_filenames_table(_flList));

    # And the FITS image, composed by the well segmented objects..
    #
    selobjhdu_S.writeto('Stamps_compose.fit',overwrite=True);
    pyfits.writeto('Stamps_compose.fits',selobjimg_S,overwrite=True)

    return;

# ---

if __name__ == '__main__':
    if len(sys.argv) < 3:
        print("Usage:\n   %s  <RegionFile.reg> <Image.fits>" % (os.path.basename(sys.argv[0])));
        sys.exit(0);
    try:
        run(sys.argv[1],sys.argv[2]);
    except ValueError as e:
        print("Error: %s" % e, file=sys.stderr);
        sys.exit(2);
    print("Done.")
    
