#! /usr/bin/python

# Examples

# ./pvaluesH.py -f example-hypergeom-test.txt -H active -m exact
# ./pvaluesH.py -f example-hypergeom-test.txt -H resting -m exact

# ./pvaluesH.py -f VH-spec-exple.txt -H active -m exact



import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import pdb
from progressbar import * 
import Gnuplot

import gmpy
#import gmpy2
#from gmpy2 import mpfr


def nbIntConfigsLk(L,k):
    return gmpy.comb(L-1,k-1)


def nbParamsLkp(L,k,p):
    return pow(p,k) * gmpy.comb(L-1,k-1)
    

def nbDataSLk(S,L,k):
    return S*gmpy.comb(L,k)


def dump_table(L,p,S, kmax):

    # nb interval models
    str = "$\\nbModelsLk{L}{k}$ &"
    for k in range(2, kmax + 1):
        str += "{:.2}".format(nbIntConfigsLk(L,k))
        if (k<kmax): str += " & "
        else:     str += "\\\\"
    print str    
    
    # nb parameters
    str = "$\\nbParamsLkp{L}{k}{p}$ &"
    for k in range(2, kmax + 1):
        str += "{:.2}".format(nbParamsLkp(L,k,p))
        if (k<kmax): str += " & "
        else:     str += "\\\\"
    print str    
    
    # nb data k tuples
    str = "$\\nbDataSLk{S}{L}{k} / \\nbParamsLkp{L}{k}{p}$ &"
    for k in range(2, kmax + 1):
        str += "{:.2}".format(round(1.*nbDataSLk(S, L,k) / nbParamsLkp(L,k,p), 2))
        if (k<kmax): str += " & "
        else:     str += "\\\\"
    print str    

dump_table(13,5,100000, 8);
print "\n\n";
dump_table(13,20,100000, 8);
