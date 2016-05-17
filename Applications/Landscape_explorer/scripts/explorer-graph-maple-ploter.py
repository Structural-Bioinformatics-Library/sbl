#! /usr/bin/python


# todo: add options for bounding box

import pdb
import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import random
import math


# Project
#i################################################################################
## ./explorer-graph-maple-ploter.py -f rastri-trrt-15498.txt -n 12
## one line: the 6 coords of the endpoints + the elevation

## this script generates a maple command displaying a graph,
## to be loaded on top of the heat map

class Project:


    def __init__(self, options):
        self.options = options

    def run(self):
        self.trrt()

    # this function creates a maple object of type CURVES, to be displayed
    # on top of the contour plot
    def trrt(self):

        fp = open(self.options.ifname)
        lines = fp.readlines()
        print "num lines: ",len(lines)

        #pdb.set_trace()
        numsegs = len(lines)
        if self.options.numsegs:
            numsegs = int(self.options.numsegs)

        # line([0, 0], [3, 4], color = red, linestyle = dash)
        mpl_pref = "CURVES("
        mpl_core = ""
        mpl_tot = "gr := ["
        mpl_suff_1 = ", COLOR(RGB, 0, 0, 0), linestyle = solid, thickness = 5)"
        mpl_suff_2 = ", COLOR(RGB, 1, 0, 0), linestyle = dash, thickness = 20)"
        n = 0
        next_hybrid = options.hybrid
        for line in lines:
            if n > numsegs: break
            n += 1

            if options.hybrid > 0 and n > 0 and n == next_hybrid:
                if next_hybrid > options.hybrid:
                    mpl_tot += ","
                mpl_tot += mpl_pref + "[" + mpl_core + "]" + mpl_suff_1
                mpl_suff_1 = ", COLOR(RGB, %.2f, %.2f, %.2f), linestyle = solid, thickness = 5)" % (random.random(), random.random(), random.random())
                
                mpl_core = ""
                next_hybrid += 1 + options.hybrid
                continue
            #elif options.hybrid > 0 and n > 0 and n == (next_hybrid + 1):
            #    mpl_tot += "," + mpl_pref + "[" + mpl_core + "]" + mpl_suff_2
            #    mpl_core = ""
            #    next_hybrid += 1 + options.hybrid
                
            line = line.rstrip()
            tab = re.split('\s+', line)
            
            if options.hybrid == 0:
                if n > 1:
                    mpl_core += ","
                mpl_core  += mpl_pref + "[[%s, %s, %s], [%s, %s, %s]]" % (tab[0], tab[1], tab[2], tab[3], tab[4], tab[5]) + mpl_suff_1
            else:
                if mpl_core != "":
                    mpl_core += ", "
                else:
                    mpl_core += "[%s, %s, %s], " % (tab[3], tab[4], tab[5])
                mpl_core += ("[%s, %s, %s]" % (tab[0], tab[1], tab[2]))
            
        if options.hybrid == 0:
            mpl_tot += mpl_core
                
        ofn = self.options.ifname
        suff = "-%s.mpl" % numsegs
        ofn = re.sub("\.txt", suff, self.options.ifname)
        ofp = open(ofn, "w")

        #str = mpl_pref + mpl_core + mpl_suff
        mpl_tot += "]:"
        ofp.write(mpl_tot)
        ofp.close()
        print "done"


# 2 options: -f  onename; -l file containing a list
# -o dir into which files are copied; remove prefix???
#
##================================================================================
#options


parser = OptionParser()
# fetch one file
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Line segments")
parser.add_option("-n", "--num-segs", dest="numsegs", help="Num segments")
parser.add_option("--hybrid", dest="hybrid", type=int, default=0, help="Num steps of hybrid")

# some action
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")

(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
