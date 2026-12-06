#!/usr/bin/env python

import sys;
import os;

import re;
import string;
import numpy as np;
import astropy.io.fits as pyfits;

import sltools;
from sltools.image import segmentation_ids as segobjs;
from sltools.catalog import fits_data as fts;

# ---

def correlate_SEtables(filenames,centroids):
    """
    Look for SE features for each centroid on seg. images
    
    A list of segmented image filenames is read from 'filenames'
    together with the list of 'centroids' (x,y). The (x,y) information
    is used to read the corresponding (segmented) object on seg. image
    and then - with the ID just read -, the particular object features
    is read from SE' catalog.
    
    So far, the catalog filename corresponding to the image filename is
    recovered substituting the ".fits" image filename extension with 
    "_cat.fit" extension.
    
    Input:
     - filenames : [str,]
        List of original image filenames
     - centroids : [(int,int),]
        List of objects centroids
    
    Output:
     - tbhdu : pyfits.BinTableHDU
        Table (HDU) with object features
    
    ---
    """
    imgname = '';
    _tbList = [];
    # Detect objects corresponding to given centroids..
    #
    for i in range(len(centroids)):
        if filenames[i] != imgname:
            imgname = filenames[i];
            segname = re.sub(".fits","_seg.fits",imgname);
            catname = re.sub(".fits","_cat.fit",imgname);
            segimg = pyfits.getdata(segname);
            tbhdu_sex = pyfits.open(catname)[1];
            
        objID = segobjs.centroid2id(segimg,centroids[i]);
        _tbList.append(fts.select_entries(tbhdu_sex,'NUMBER',objID));

    new_tbhdu = _tbList[0];
    for i in range(1,len(_tbList)):
        new_tbhdu = fts.extend_tbHDU(new_tbhdu,_tbList[i]);

    return new_tbhdu;
