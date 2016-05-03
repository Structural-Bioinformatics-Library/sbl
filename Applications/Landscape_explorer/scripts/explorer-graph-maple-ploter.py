#! /usr/bin/python


# todo: add options for bounding box

import pdb
import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import subprocess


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
        mpl_pref = "gr := CURVES("
        mpl_core = ""

        mpl_suff = ", color = red, linestyle = dash, thickness = 5);"
        n = 0
        for line in lines:
            if n > numsegs: break
            
            line = line.rstrip()
            tab = re.split('\s+', line)
            if mpl_core != "": mpl_core += ", "
            mpl_core += ("[[%s, %s], [%s, %s]]" % (tab[0], tab[1], tab[3], tab[4]))
            n += 1
            
        ofn = self.options.ifname
        suff = "-%s.mpl" % numsegs
        ofn = re.sub("\.txt", suff, self.options.ifname)
        ofp = open(ofn, "w")

        str = mpl_pref + mpl_core + mpl_suff
        ofp.write(str)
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

# some action
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")

(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
