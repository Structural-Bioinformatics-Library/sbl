#! /usr/bin/python3 -W ignore

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

from os import path
import pdb
import sys

def model(options):
    res = "%s-all.txt" % re.sub(".pdb", "", options.pdb)
    cmd = "rm " + res

    if os.path.exists(res):
        os.system(cmd)

    for i in range(0, len(options.dvalues)):
        cmd = "sbl-spectrus-run.py -f %s -c %s --dzero %s >> %s" % (options.pdb, options.chain, options.dvalues[i], res)
        print(cmd)
        if not options.dry:
            os.system(cmd)


    cmd = "ack --no-color \"view best\" " + res
    lines = os.popen(cmd).readlines()
    for line in lines:
        print(line)

    cmd = "ack --no-color quality " + res
    lines = os.popen(cmd).readlines()
    for line in lines:
        print(line)


#i################################################################################
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", dest="pdb", help="Input PDB file")
parser.add_argument("-c", dest="chain", help="Chain")
parser.add_argument("--dry", dest="dry", action="store_true", default=False, help="Chain")

parser.add_argument("-d", dest="dvalues", type=int, nargs='+', default=[0, 3.5,7], help="Input PDBID file")
options = parser.parse_args()
#options_map = vars(options)

if options.pdb != None and options.chain != None:
    model(options)
