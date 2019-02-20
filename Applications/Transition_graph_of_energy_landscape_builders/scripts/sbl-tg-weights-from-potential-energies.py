#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import sys, numpy
import re

# Compute a weight from a potential energy
class Project:
    def __init__(self, options):
        self.options = options

    def run(self):
        if self.options.ifname:
            # odir imposed
            #pdb.set_trace()
            if self.options.odir:
                aux = os.path.split(self.options.ifname)
                ofname = "%s/%s" % (self.options.odir, aux[1])
                ofname = re.sub("\.[\w]+", "-weights.txt", ofname)
            # default: same directory
            else:
                ofname = re.sub("\.[\w]+", "-weights.txt", self.options.ifname)

            ifp = open(self.options.ifname)
            ofp = open(ofname, "w")
            exps = [numpy.exp(-float(l)) for l in ifp]
            vals = [v/numpy.sum(exps) for v in exps]
            for v in vals: ofp.write( ("%s\n" % v) )
            ofp.close()
            print("Sum of values:%s" % sum(vals))
            return ofname

#options
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", help="Output directory")

#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")


(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
