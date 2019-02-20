#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import sys, numpy

class TG_weight_from_PE:

    def __init__(self, options):
        self.options = options

    def run(self):
        if self.options.ifname:
            ofname = re.subs("\.[\w]+", ".z", ifname)

            ifp = open(self.options.ifname)
            ofp.open(ofname, "w")
            exps = [numpy.exp(-float(l)) for l in ifp]
            vals = [v/numpy.sum(exps) for v in exps]
            for v in vals: ofp.write(vals)
            ofp.close()


#options
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")


(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
