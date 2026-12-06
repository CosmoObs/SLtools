#!/usr/bin/env python
"""
Segment, cutout and filter a list of object positions

Function(s) defined here are meant to read informations from a DS9 region file (.reg)
and proceed with segmentation, postage stamps and catalogs creation, etc.

DS9 SAOImage imaging and data visualization : http://hea-www.harvard.edu/RD/ds9/
"""

##@package pipelines
##@file eyescan

import sys
import astropy.io.fits as pyfits
import logging
import os
import re

from sltools.io import log
from sltools.catalog import ascii_data as asc
from sltools.catalog import fits_data as fts
from sltools.image import imcp
from sltools.image import segmentation_ids as segobjs
from sltools.image import sextractor as SE
from sltools.catalog import table_matching as tbmtch

# ---

# Sextractor Params:
PARAMS=['NUMBER','ELONGATION','ELLIPTICITY','ISOAREA_IMAGE','A_IMAGE','B_IMAGE','THETA_IMAGE','X_IMAGE','Y_IMAGE','X2_IMAGE','Y2_IMAGE','XY_IMAGE']

def run(regionfile, imagefile, args={}, preset='', shape=(100,100), tablefile=None, stampsfile="pstamp_"):
    """
    Runs the pipeline for arc postage stamps creation and segmentation (in this order)
    
    For each region in the (DS9) 'regionfile', a postage stamp of size 'shape'
    is cut around it and segmented with Sextractor. The object at the stamp
    center, or the nearest one if there is none, is written to its own image
    (the "nearest arc") and its properties to the output table.

    Sextractor config parameters can be passed using 'args'. So far, catalog output 
    parameters are declared through the global variable 'PARAMS'.
    Use 'preset' for optimized settings. See sltools.image.sextractor for more info.
    
    Input:
     - regionfile      str : DS9 region file, in image pixels
     - imagefile       str : FITS filename
     - args  {'key',value} : Sextractor config params
     - preset          str : See sltools.image.sextractor
     - shape     (int,int) : Object cutouts shape (dx,dy)
     - tablefile       str : FITS table output filename; default is
                             '<image>_arcscat.fits'
     - stampsfile      str : Stamps filename prefix, after '<image>_'
    
    Output:
     Writes, next to 'imagefile', for each region at (x, y):
      '<image>_<stampsfile><x>_<y>.fits' : the postage stamp
      '<image>_nrstArc_<x>_<y>.fits'     : the stamp pixels of the chosen object
     and the 'tablefile' FITS table with the chosen objects properties
     ('PARAMS') and the stamp FILENAME, one row per region with an object.
     Regions whose stamp has no object are skipped; if none has, the table
     is not written. Raises ValueError, before writing anything, if a region
     is not in image pixels or has its center outside the image.
    
    ---
    """
    
    rootname = os.path.splitext(imagefile)[0]
    if tablefile is None:
        tablefile = rootname+"_arcscat.fits"
    
    # Object's centroid will be placed over postamp's central point
    x_i = shape[0]//2
    y_i = shape[1]//2
    x_size,y_size = shape
    # O mesmo ponto em pixels FITS (origem 1), como X_IMAGE e Y_IMAGE do Sextractor
    stamp_center = (x_i+1, y_i+1)

    tbList = []
    flList = []
    
    # Read DS9 regionfile and input imagefile..
    #
    D_in = asc.read_ds9cat(regionfile)
    img,hdr = pyfits.getdata(imagefile,header=True)

    # Regiões DS9 usam pixels FITS (origem 1); os arrays, índices de origem 0.
    # Regiões fora da imagem ou em coordenadas do céu levantam ValueError.
    XY = asc.ds9_image_positions(D_in, img.shape, hdr)
    X = D_in['x']
    Y = D_in['y']
    logging.debug("Centroids: %s",XY)

    # Uma tabela de uma execução anterior não pode sobrar se esta não gravar outra.
    if os.path.exists(tablefile):
        os.remove(tablefile)

    if len(XY) == 0:
        logging.warning("No objects in given Centroids list. Finishing.")
        return

    # For each "centroid":
    #
    for i,(xc,yc) in enumerate(XY):

        logging.info("Process %s, point: %s",i,(X[i],Y[i]))
        
        # Take a snapshot
        #
        obj,obj_hdr = imcp.cutout(img,hdr,xc=xc,yc=yc,x_size=x_size,y_size=y_size)
        file_i = rootname+"_"+stampsfile+str(X[i])+"_"+str(Y[i])+".fits"
        pyfits.writeto(file_i,obj,obj_hdr,overwrite=True)

        logging.info("Snapshot %s created",file_i)
        
        # Run Sextractor over newly created sanpshot..
        #
        Dsex = SE.run_segobj(file_i, PARAMS, args=args, preset=preset)   ### SEXTRACTOR CALL
        segimg = pyfits.getdata(Dsex['SEGMENTATION'])
        cathdu = pyfits.open(Dsex['CATALOG'])[1]
        
        logging.info("Segmentation done.")
        logging.info("Files %s,%s,%s created",Dsex['SEGMENTATION'],Dsex['OBJECTS'],Dsex['CATALOG'])

        if len(cathdu.data) == 0:
            logging.warning("No objects in the stamp of point %s. Skipping it.",(X[i],Y[i]))
            continue
        
        objID = segobjs.centroid2id(segimg,(x_i,y_i))

        # The following block searchs for the nearest neighbour and check if the IDs are
        # in accordance. If the given centroid is not part of an object (i.e, ID==0), 
        # the nearest object is taken in place; and if the IDs do not match and non-zero
        # valued just an warning is printed to "debug" level.
        #
        centroids_sex = list(zip(cathdu.data.field('X_IMAGE'),cathdu.data.field('Y_IMAGE')))
        [ logging.debug("SE Centroids: %s",_c) for _c in centroids_sex ]

        # As posições do catálogo são do selo: compara com o centro do selo.
        nrst_indx_dist = tbmtch.nearest_neighbour([stamp_center],centroids_sex)
        logging.debug("Nearest point index|distance: %s (length:%s)",nrst_indx_dist,len(nrst_indx_dist))

        _indx,_dist = nrst_indx_dist[0]
        nrst_obj = cathdu.data[_indx]

        _id = nrst_obj.field('NUMBER')
        if objID == 0:
            objID = _id
            logging.warning("Object ID is 0 for Centroid:%s. Using object (ID) %s, instead.",(X[i],Y[i]),_id)
        if objID != _id:
            logging.debug("Oops, two different objects were found matching point %s, objIDs %s and %s",(X[i],Y[i]),objID,_id)
        
        logging.info("ObjectID: %s being readout",objID)
        tbList.append(fts.select_entries(cathdu,'NUMBER',objID))
        flList.append(file_i)
        
        arc_i = rootname+"_nrstArc_"+str(X[i])+"_"+str(Y[i])+".fits"
        arc = imcp.select(segimg,obj,objID)
        pyfits.writeto(arc_i,arc,obj_hdr,overwrite=True)

    if not tbList:
        logging.warning("No objects found in the stamps. No table written.")
        return

    # Create output table
    new_tbhdu = tbList[0]
    for i in range(1,len(tbList)):
        new_tbhdu = fts.extend_tbHDU(new_tbhdu,tbList[i])

    tb_flList = fts.dict_to_tbHDU({'filename':flList})
    new_tbhdu = fts.merge_tbHDU(new_tbhdu,tb_flList)

    new_tbhdu.writeto(tablefile,overwrite=True)

    return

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
    
