"""Module to read/write ascii catalog files (CSV and DS9)"""

##@package catalogs
##@file ascii_data

"""
The following functions are meant to help in reading and writing text CSV catalogs 
as well as DS9 region files. Main structure used is dictionaries do deal with catalog 
data in a proper way.
"""

import sys
import logging
import csv
import re
import string

import numpy as np

# ---
def dict_to_csv(columns, fieldnames=[], filename='cat.csv', mode='w', delimiter=','):
    """
    Write a CSV catalog from given dictionary contents
    
    Given dictionary is meant to store lists of values corresponding to key/column in the
    csv file. So that each entry 'fieldnames' is expected to be found within 'columns'
    keys, and the associated value (list) will be written in a csv column
    
    Input:
     - columns     {str:[]} : Contents to be write in csv catalog
     - fieldnames     [str] : List with fieldnames/keys to read from 'columns'
     - filename         str : Name of csv catalog to write
     - mode             str : Write a new catalog, 'w', or append to an existing one, 'a'.
     - delimiter        str : Delimiter to use between columns in 'filename'
    
    Output:
     * If no error messages are returned, a file 'filename' is created.
    
    
    Example:

    >>> D = {'x':[0,0,1,1],'y':[0,1,0,1],'id':['0_0','0_1','1_0','1_1'],'z':[0,0.5,0.5,1]} #
    >>> fields = ['id','x','y','z'] #
    >>> #
    >>> dict_to_csv( D, fields, filename='test.csv') #
    >>> #
    >>> import os #
    >>> #

    ---
    """

    dictionary  = columns.copy()
    
    if fieldnames == []:
        fieldnames = list(dictionary.keys())
        
    for k in fieldnames:
        if isinstance(dictionary[k], (list, tuple, np.ndarray)):
            dictionary[k] = list(dictionary[k])
        else:
            dictionary[k] = [dictionary[k]]
        
    logging.debug("Fields being written to (csv) catalog: %s",fieldnames)
    
    max_leng = max([ len(dictionary[k])  for k in fieldnames ])

    for k in fieldnames:
        leng = len(dictionary[k])
        if leng != max_leng:
            dictionary[k].extend(dictionary[k]*(max_leng-leng))
    
    catFile = open(filename,mode)
    catObj = csv.writer(catFile, delimiter=delimiter)
    catObj.writerow(fieldnames)
    
    LL = [ dictionary[k] for k in fieldnames ]
    for _row in zip(*LL):
        catObj.writerow(_row)
    catFile.close()

    return
    
# ---
def dict_from_csv(filename, fieldnames, header_lines=1, delimiter=',',dialect='excel'):
    """
    Read CSV catalog and return a dictionary with the contents
    
    dict_from_csv( filename, fieldnames, ...) -> {}
    
     To each column data read from 'filename' is given the respective 'fieldnames' entry.
    (So that is expected that len(filednames) == #filename-columns)
     It is expected that the first lines of the CSV file are header lines (comments). The 
    amount of header lines to avoid reading is given through 'header_lines'. 'delimiter' 
    specifies the field separators and 'dialect' is the CSV pattern used.
    
    Use 'header_lines' to remove non-data lines from the head of the
    file. Header lines are taken as comments and are not read.
    
    Input:
     - filename      str : Name of csv catalog to read
     - fieldnames  [str] : Fieldnames to be read from catalog
     - header_lines  int : Number of lines to remove from the head of 'filename'
     - delimiter     str : Delimiter to use between columns in 'filename'
     - dialect       str : CSV file fine structure (See help(csv) for more info)
    
    Output:
     - {*fieldnames}
    
    Example:

#    >>> import os 
#    >>> os.system('grep -v "^#" /etc/passwd | head -n 3 > test.asc')
#    0
#    >>> s = os.system('cat test.asc')
    nobody:*:-2:-2:Unprivileged User:/var/empty:/usr/bin/false
    root:*:0:0:System Administrator:/var/root:/bin/sh
    daemon:*:1:1:System Services:/var/root:/usr/bin/false
    >>>
    >>> D = dict_from_csv('test.asc',['user','star'],delimiter=':',header_lines=0)
    >>>

    ---
    """

    # Initialize output dictionary
    Dout = {};
    for k in fieldnames:
        Dout[k] = [];
    
    #Initialize csv reader
    catFile = open(filename,'r');

    lixo_head = [ next(catFile) for i in range(header_lines) ];

    catObj = csv.DictReader(catFile,fieldnames,delimiter=delimiter,dialect=dialect);
    for row in catObj:
        for k in fieldnames:
            Dout[k].append(row[k]);

    return Dout;

# ---
def write_ds9cat(x,y,size=20,marker='circle',color='red',outputfile='ds9.reg',filename='None'):
    """
    Function to write a ds9 region file given a set of centroids
    
    It works only with a circular 'marker' with fixed
    radius for all (x,y) - 'centroids' - given.
    
    Input:
     - x : int | []
        X-axis points
     - y : int | []
        Y-axis points
     - size : int | []
     - marker : str | [str]
     - outputfile : str | [str]

    Output:
     <bool>

    Example:
    
    >>> write_ds9cat(x=100,y=100,outputfile='test.reg')
    >>> 
    >>> import os
    >>> s = os.system('cat test.reg')
    # Region file format: DS9 version 4.1
    # Filename: None 
    global color=green dashlist=8 3 width=1 font="helvetica 10 normal" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1
    image
    circle(100,100,20) # color=red
    >>> 
    >>> 
    >>> 
    >>> write_ds9cat(x=[1,2],y=[0,3],outputfile='test.reg',size=[10,15],marker=['circle','box'])
    >>> 
    >>> s = os.system('cat test.reg')
    # Region file format: DS9 version 4.1
    # Filename: None
    global color=green dashlist=8 3 width=1 font="helvetica 10 normal" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1
    image
    circle(1,0,10) # color=red
    box(2,3,15,15,0) # color=red
    >>> 
    
    """


    try:
        if len(x) != len(y):
            print("X and Y lengths do not math. Check their sizes.", file=sys.stderr);
            return False;
    except:
        x = [x];
        y = [y];
        
    centroids = list(zip(x,y));
    length = len(centroids);
    
    # Lets verify if everyone here is a list/tuple:
    #
    try:
        len(size);
    except TypeError:
        size = [size];
    _diff = max(0,length-len(size))
    if _diff:
        size.extend([ size[-1] for i in range(0,_diff+1) ]);
    #
    if type(marker) == type(str()):
        marker = [marker];
    _diff = max(0,length-len(marker))
    if _diff:
        marker.extend([ marker[-1] for i in range(0,_diff+1) ]);
    #
    if type(color) == type(str()):
        color = [color];
    _diff = max(0,length-len(color))
    if _diff:
        color.extend([ color[-1] for i in range(0,_diff+1) ]);

    output = open(outputfile,'w');
    # DS9 region file header
    output.write("# Region file format: DS9 version 4.1\n");
    output.write("# Filename: %s\n" % (filename));
    output.write("global color=green dashlist=8 3 width=1 font=\"helvetica 10 normal\" ");
    output.write("select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1\n");
    output.write("image\n");

    for i in range(length):
        if marker[i] == 'circle':
            output.write("circle(%s,%s,%s) # color=%s\n" % (x[i],y[i],size[i],color[i]));
        elif marker[i] == 'box':
            output.write("box(%s,%s,%s,%s,0) # color=%s\n" % (x[i],y[i],size[i],size[i],color[i]));
        
    output.close();
    
    return
    
# ---

def read_ds9cat(regionfile):
    """ Function to read ds9 region file

    Only regions marked with a 'circle' or 'box' are read.
    'color' used for region marks (circle/box) are given as
    output together with 'x','y','size' as list in a
    dictionary. The key 'filename' in the output (<dict>) gives
    the filename in the 'regionfile'.

    'system' gives the coordinate system of each region ('image',
    'physical', 'fk5', ...). As in DS9, it is 'physical' until the
    file declares another one, and a region without color gets the
    color of the 'global' line ('green' by default). Values are
    returned as given in the file: pixels for 'image' and 'physical',
    sky coordinates otherwise. Use ds9_image_positions to convert
    them to array indices.

    Input:
     - regionfile   :   ASCII (ds9 format) file

    Output:
     -> {'filename':str,'x':[],'y':[],'size':[],'marker':[],'color':[],'system':[]}


    Example:

    >>> write_ds9cat(x=[1,2],y=[0,3],outputfile='test.reg',size=[10,15])
    >>>
    >>> D = read_ds9cat('test.reg')
    >>>

    """

    D_out = {'filename':'', 'marker':[], 'color':[], 'x':[], 'y':[], 'size':[], 'system':[]};

    def number(value):
        value = value.strip();
        for convert in (int, float):
            try:
                return convert(value);
            except ValueError:
                pass;
        return value;

    system = 'physical';
    global_color = 'green';

    fp = open(regionfile,'r');

    for line in fp.readlines():

        line = line.strip();
        if line.startswith('#'):
            if (re.search("Filename",line)):
                imagename = line.split("/")[-1];
                D_out['filename'] = re.sub("# Filename: ","",imagename).rstrip('\n');
            continue;

        # As propriedades da região (cor etc.) vêm depois do '#'.
        body, _, props = line.partition('#');
        if body.strip().startswith('global'):
            _cl = re.search(r'color=(\S+)', body);
            if _cl:
                global_color = _cl.group(1);
            continue;

        _cl = re.search(r'color=(\S+)', props);
        color = _cl.group(1) if _cl else global_color;

        # Uma linha pode ter vários comandos separados por ';', como 'fk5;circle(...)'.
        for part in body.split(';'):
            part = part.strip();
            # Uma palavra isolada é um sistema de coordenadas, como 'image' ou
            # 'fk4-no-e'. O formato DS9 não distingue maiúsculas.
            if re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*', part):
                system = part.lower();
                continue;

            _fg = re.match(r'[+-]?\s*(circle|box)\s*\(([^)]*)\)', part, re.IGNORECASE);
            if not _fg:
                continue;
            marker = _fg.group(1).lower();
            values = _fg.group(2).split(',');
            if marker == 'box':
                x, y, dx, dy = values[:4];
                dx, dy = number(dx), number(dy);
                # Tamanhos com unidade (10") ficam como texto.
                size = dx if isinstance(dx, str) or isinstance(dy, str) else max(dx, dy);
            else:
                x, y, size = values[:3];
                size = number(size);

            D_out['x'].append(number(x));
            D_out['y'].append(number(y));
            D_out['size'].append(size);
            D_out['color'].append(color);
            D_out['marker'].append(marker);
            D_out['system'].append(system);

    fp.close();
    return D_out;


def ds9_image_positions(regions, shape, hdr=None):
    """ Array indices (x, y) of the centers of DS9 regions given in pixels

    DS9 pixels start at 1 and each pixel spans +-0.5 around its center;
    the indices start at 0. Regions must be in 'image' coordinates, or
    in 'physical' ones when the image header has no LTV/LTM transform.
    Without a 'system' key, as in DS9, the regions are 'physical'.

    Input:
     - regions : dict
        Output of read_ds9cat
     - shape : (int, int)
        Image shape (ny, nx)
     - hdr : FITS header
        Image header, to check the 'physical' coordinates

    Output:
     -> [(x, y),] : array indices of each region center

    Raises ValueError for regions in other coordinate systems or with
    the center outside the image.
    """

    identity = {'LTV1': 0, 'LTV2': 0, 'LTM1_1': 1, 'LTM2_2': 1, 'LTM1_2': 0, 'LTM2_1': 0};

    systems = regions.get('system', ['physical'] * len(regions['x']));

    positions = [];
    for i, (x, y, system) in enumerate(zip(regions['x'], regions['y'], systems)):
        if system == 'physical' and hdr is not None and any(
                hdr.get(key, value) != value for key, value in identity.items()):
            raise ValueError("Region %d is in 'physical' coordinates, which differ from image "
                             "pixels in this image (LTV/LTM keywords); save the regions in 'image'." % i);
        if system not in ('image', 'physical'):
            raise ValueError("Region %d is in '%s' coordinates; save the regions in 'image'." % (i, system));

        xi = int(np.floor(float(x) - 0.5));
        yi = int(np.floor(float(y) - 0.5));
        if not (0 <= xi < shape[1] and 0 <= yi < shape[0]):
            raise ValueError("Region %d, centered at (%s, %s), is outside the %dx%d image."
                             % (i, x, y, shape[1], shape[0]));
        positions.append((xi, yi));

    return positions;

# ---
if __name__ == "__main__":
    import doctest;
    doctest.testmod()
