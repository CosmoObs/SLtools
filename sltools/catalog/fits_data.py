""" Module to deal with FITS catalog read/access """

##@file fits_data

import sys;
import numbers;

import astropy.io.fits as pyfits;
import string;
import numpy as np;
import re;

# ---

def sort_by_column(tbhdu,fieldname):


    """
    Sort a FITS table HDU by the its "fieldname" column in increasing order. 
    
    Inputs:
     - tbhdu: FITS table HDU
     - fieldname <str> : field name of the column to sort

    Output:
     - new tbhdu with data sorted according to 'fieldname' column
    
    """
    from operator import itemgetter, attrgetter

    coldefs = tbhdu.columns
    tbdata = tbhdu.data
    index = tbdata.names.index(fieldname)
        
    sorted_data = np.transpose(sorted(tbdata,key=itemgetter(index)))


    cols = [];
    for i in range(len(coldefs.names)):
        cols.append( pyfits.Column(name=coldefs[i].name, format=coldefs[i].format, array=sorted_data[i]) );
    coldefs = pyfits.ColDefs(cols);
    
    return pyfits.BinTableHDU.from_columns(coldefs);
    

def merge_tbHDU(tbhdu_A, tbhdu_B):
    """
    Merge two tables (HDU) columns
    
    A new table (HDU) containing table 'A' and 'B'
    columns is output. It is expected that both tables
    lines are the same (same order). If one of them 
    has fewer lines, 0/NULL value is given to complete
    the lines/columns.
    
    Input:
     - tbhdu_A : pyfits.BinTableHDU
     - tbhdu_B : pyfits.BinTableHDU
    
    Output:
     - tbhdu : pyfits.BinTableHDU
        Result from input tables merge
    
    ---
    """
    
    new_tb = tbhdu_A.columns + tbhdu_B.columns;
    
    return pyfits.BinTableHDU.from_columns(new_tb);

# ---

def extend_tbHDU(tbhdu_A, tbhdu_B):
    """
    Extend first tbHDU with second entries

    The output is a table (HDU) with column 'B' lines
    extending 'A' entries. Column names on both input
    table need to be the same.
    
    Input:
     - tbhdu_A : FITS binary table HDU
     - tbhdu_B : FITS binary table HDU
    
    Output:
     - tbhdu : FITS binary table HDU
        Result from extention, A+B
    
    ---
    """
    
    Nrows_A = tbhdu_A.header['NAXIS2'];
    Nrows_B = tbhdu_B.header['NAXIS2'];
    Nrows = Nrows_A + Nrows_B;
    
    new_tb = pyfits.BinTableHDU.from_columns(tbhdu_A.columns,nrows=Nrows);
    
    # As colunas de uma tabela selecionada de outra podem apontar para a
    # tabela original, então as linhas de A também são copiadas.
    for name in tbhdu_A.columns.names:
        new_tb.data.field(name)[:Nrows_A] = tbhdu_A.data.field(name);
        new_tb.data.field(name)[Nrows_A:] = tbhdu_B.data.field(name);
    
    return new_tb;
    
# ---

def select_columns(tbhdu, *fieldnames): 
    """
    Select particular columns from given table
    
    A new table with only the asked columns ('fieldnames')
    is output.

    Input:
     - tbhdu : pyfits.open('data.fit')[?]
        Table HDU, often "?" equals 1
     - cols : str,
        Comma separated list of variables to be read from 'hdulist'

    Output:
     -> (new) BinTableHDU, with just the selected fields
    
    ---
    """
        
    coldefs = tbhdu.columns;
    tbdata = tbhdu.data;
    inds = [ tbdata.names.index(id.upper()) for id in fieldnames ];
    cols = [];
    for i in inds:
        cols.append( pyfits.Column(name=coldefs[i].name, format=coldefs[i].format, array=tbdata.field(i)) );
    coldefs = pyfits.ColDefs(cols);
    
    return pyfits.BinTableHDU.from_columns(coldefs);

# ---

def select_rows(tbhdu, indices):
    """
    Read rows(indexes) from given HDU (catalog)
    
    A new table with only the asked table indexes,
    'indices', is output.
    
    Input:
     - tbhdu     [BinTableHDU] : FITS table HDU
     - indices          [int,] : List of indexes to read from tbhdu
    
    Output:
     -> (new) BinTableHDU : sub-selection (rows) of tbhdu

    ---
    """
    
    data = tbhdu.data.take(indices);

    return pyfits.BinTableHDU(data);
    
# ---

def select_entries(tbhdu, fieldname, values):
    """
    Read entries (lines) from given HDU (catalog)
    
    'values' matching entries in column 'fieldname'
    is used to select rows from given 'tbhdu'. A new
    table (HDU) is generated from selected lines.
    
    Input:
     - tbhdu      [BinTableHDU] : Table HDU, often "?" equals to 1
     - fieldname         [str]  : Field (column) name that 'values' should match
     - values [fieldname type]  : List of values to match in 'field' entries
    
    Output:
     -> (new) BinTableHDU : sub-selection (rows) of tbhdu
    
    ---
    """
    
    _inds = [];
    try:
        for i in values:
            _inds.extend( np.where(tbhdu.data.field(fieldname)==i)[0].tolist() );
    except:
            _inds.extend( np.where(tbhdu.data.field(fieldname)==values)[0].tolist() );


    return select_rows(tbhdu,_inds);

# ---

def sample_entries(tbhdu, **kwargs):
    """
    Retrieve a slice of given table HDU
    
    'kwargs' are keyworded arguments to pass threshold
    parameter values for the filtering. kwargs' keys are
    expected to be fieldnames in tbhdu, and the values
    can be just a single number - used as minimum threshold - 
    or a tuple - for (min,max) thresholds.
    
    Input:
     - tbhdu : pyfits.BinTableHDU
        FITS table HDU
     - kwargs : {'key1'=value1,}
        Key=Value, a dictionary

    Output:
     - tbhdu : pyfits.BinTableHDU
        Binary table HDU with selected lines
    
    ---
    """

    indices = []
    for _key in list(kwargs.keys()):

        try:
            _min,_max = kwargs[_key];
            _in = np.where(tbhdu.data.field(_key) >= _min)[0].tolist();
            _ax = np.where(tbhdu.data.field(_key) <= _max)[0].tolist();
            inds = list(set.intersection(set(_in),set(_ax)));
        
        except:
            _min = kwargs[_key];
            inds = np.where(tbhdu.data.field(_key) >= _min)[0].tolist();
    
        if (len(indices) == 0):
            indices = inds
        else:
            indices = list(set.intersection(set(indices),set(inds)))

    tbsamp = select_rows(tbhdu,indices);
    
    return tbsamp;

# ---

def dict_to_tbHDU(dic, tbname='', *fieldnames):
    """ Return a table HDU with 'dic' keys|lists
    
    This function is designed to handle lists of number/string
    values (not arrays). The 'keys' used to label 'dic' values
    (list) are used to label the output data table and each
    column format (data type) will be estimated from data.

    It can be used one-dimensional numpy arrays in 'dic' entries.
    Integers up to 32 bits are written as 'J' and wider ones as 'K';
    floats up to 32 bits as 'E' and wider ones as 'D'; booleans as 'L';
    complex numbers as 'C' or 'M'; strings as 'nA', n being the longest
    value. Lists of numeric strings become numbers.
    
    If 'fieldnames' are given, only them (from 'dic') are read
    and written to output (new) table.

    Input:
     - dic : {'key':[],}
        Dictionary with a collection of key:column data
     - tbname : str
        Output tbale header name
     - fieldnames : str,
        [optional] keys to read from 'dic'
    
    Output:
     - tbhdu : pyfits.BinTableHDU
      A HDU associated to a table with 'dic' contents
    
    ---
    """
    
    args = fieldnames;
    
    if not len(args):
        args = list(dic.keys());

    # Function verify datatypes for convertion
    #
    def is_numeric(lit):
        if isinstance(lit, (bool, np.bool_, numbers.Number)):
            return lit;
        for convert in (int, float, complex):
            try:
                return convert(lit);
            except (TypeError, ValueError):
                pass;
        return lit;
        
    c = [];
    to_header = {};
    for _arg in args:

        if type(dic[_arg]) == type(str()):
            to_header[_arg] = dic[_arg];
            continue;

        if isinstance(dic[_arg], np.ndarray):
            valores = dic[_arg]
        else:
            valores = np.asarray([ is_numeric(s_i) for s_i in dic[_arg] ])

        # O FITS só tem inteiros e reais de 32 ou 64 bits: cada tipo vai para
        # o menor formato que guarda seus valores sem perda.
        tipo = valores.dtype
        if tipo.kind == 'b':
            formato = 'L'
        elif tipo.kind in 'iu':
            formato = 'J' if tipo <= np.dtype('int32') else 'K'
        elif tipo.kind == 'f':
            formato = 'E' if tipo <= np.dtype('float32') else 'D'
        elif tipo.kind == 'c':
            formato = 'C' if tipo <= np.dtype('complex64') else 'M'
        elif tipo.kind == 'O':
            formato = 'K'
        else:
            valores = valores.astype(str)
            formato = '%dA' % max([1] + [ len(v) for v in valores.ravel() ])

        # Colunas de vetores (array 2D) guardam um vetor por linha.
        if valores.ndim > 1 and not formato.endswith('A'):
            formato = '%d%s' % (int(np.prod(valores.shape[1:])), formato)

        c.append(pyfits.Column(name=str(_arg).upper(),format=formato,array=valores));

    newtable = pyfits.BinTableHDU.from_columns(pyfits.ColDefs(c));
    newtable.name = tbname;
    
    for _k in list(to_header.keys()):
        newtable.header['HIERARCH ' + str(_k)] = (to_header[_k], 'Entry automatically added(not a list)');

    return newtable;
    
# ---

def dict_from_tbHDU(tbhdu, *fieldnames):
    """ Get a list of variables from a FITS table HDU

    Input:
     - tbhdu : pyfits.open('data.fit')[1]
        Table HDU from a FITS catalog
     - fieldnames : str,
        Comma separated list of variables to be read from 'hdulist'

    Output:
     -> {*fieldnames} : a dictionary with given *args as keys and their values

    """
    
    if not len(fieldnames):
        fieldnames = tbhdu.data.names;

    dic = {}; 
    for arg in fieldnames: 
        try:
            dic[arg] = tbhdu.data.field(arg); 
        except KeyError:
            print("Variable %s does not exist in this catalog." % arg)
    
    return dic; 



# 
# Functions below are preserved for compatibility reasons:
#
def get_fits_data(hdulist, *args):
    """ Get a list of variables from a FITS catalog

    Input:
     - hdulist : pyfits-header instance
        Header instance (pyfits.open()) of a FITS catalog
     - args : [str,]
        Comma separated list of variables to be read from 'hdulist'

    Output:
     -> {*args} : a dictionary with given *args as keys and their values

    """
    tbdata = hdulist[1].data;
    
    if ( len(args) == 0 ): 
        return (None); 

    dic = {}; 
    for arg in args: 
        try:
            dic[arg] = tbdata.field(arg); 
        except KeyError:
            print("Variable %s does not exist in this catalog." % arg)
    
    return (dic); 
