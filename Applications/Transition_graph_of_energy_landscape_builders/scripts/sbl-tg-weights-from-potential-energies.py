#! /usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import sys, numpy
import re

from TG_weights_from_normalized_boltzmann import *

# Compute a weight from a potential energy
class Project:
    def __init__(self, options):
        self.options = options

    def run(self):
        if self.options.ifname:
            TG_weights_from_normalized_boltzmann.get_weights(energies1, odir)

#options
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", help="Output directory")

#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")


(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
