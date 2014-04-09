#!/usr/bin/python

import re  #regular expressions 

import sys #misc system
import os
from optparse import OptionParser

#i################################################################################
class Engine:

    def __init__(self, options):
        self.prog_options = options
        self.filename = options.ifile
        self.dimension =int(options.dim)
        self.BLNseq ="BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL"
#ii################################################################################

    def write_pdb_bln(self, fout, x3d, atomtypes=None):
        """ Write coords (3D array) of a frame to fout in pdb format."""
        # Adapt from biopython's format string
        #ATOM   1583  CA  THR B  76      12.770   6.132  85.468  1.00 35.74
        #_ATOM_FORMAT_STRING="%s%5i %-4s%c%3s %c%4i%c   %8.3f%8.3f%8.3f%6.2f%6.2f      %4s%2s%2s\n"
        format = "ATOM  %5i %-4s %3s  %4i   %8.3f%8.3f%8.3f%6.2f%6.2f      %4s"
        print "atomtypes: " 
        print atomtypes
        if atomtypes is None:
            atomtypes = [ "B" for c in x3d ]
        for i in range(len(x3d)):
            if atomtypes[i] == "B":
                atomtype = 'B'
                atomname = " CA "
                resname = "LEU"
            elif atomtypes[i] == "L":
                atomtype = 'L'
                atomname = " CA "
                resname = "SER"
                atomtype = 'O'
            elif atomtypes[i] == "N":
                atomtype = 'N'
                atomname = " CA "
                resname = "ALA"
                atomtype = 'N'
            else:
                print "write_pdb_bln: Non-existent BLN atom type"
                #print "write_pdb_bln", i, i+1, atomname, resname, x3d
            print >> fout, format % (i+1, atomname, resname, i+1, x3d[i][0], x3d[i][1], x3d[i][2], 1.0, 0.0, atomtype)
        print >> fout, 'END'


    def run(self):
        f = open(self.filename, 'r')

        print self.filename
        fout_fn = self.filename + ".pdb"
        fout = open(fout_fn, 'w')

        atomtypes = self.BLNseq[0:self.dimension]
        print atomtypes

        for line in f.readlines():
#            print line.strip().split(" ")
            x = line.strip().split(" ") 
            x3d = []
 #           for coord in line:
 #               x.append(coord)
            print "x: "
            print x
            for i in range(0,len(x)/3):
                x3d.append([])
                x3d[i].append(float(x[3*i]))
                x3d[i].append(float(x[3*i+1]))
                x3d[i].append(float(x[3*i+2]))
            print "x3d: "
            print x3d
            self.write_pdb_bln(fout, x3d, atomtypes)

        fout.close()



## parsing the command line
#i################################################################################
parser = OptionParser()

parser.add_option("-f", "--ifile", dest="ifile", help="input FILE", metavar="FILE")
parser.add_option("-d", "--dim", dest="dim", help="dimension", metavar="FILE")


## Main
#i################################################################################
(options, args) = parser.parse_args()
eng = Engine(options)
eng.run()
