#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

from SBL import Molecular_cradle_step1 as MC1

#options
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")


(options, args) = parser.parse_args()

# Build the options for step1
options1 = MC1.Molecular_cradle_step1_options(options)

# Launch step1 using these options
step1 = MC1.Molecular_cradle_step1(options1)
step1.run()
