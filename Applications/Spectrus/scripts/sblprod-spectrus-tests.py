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

def model(pdbid, chain, dvalues):
    res = "%s-all.txt" % pdbid
    cmd = "rm " + res

    if os.path.exists(res):
        os.system(cmd)

    for i in range(0, len(dvalues)):
        cmd = "sbl-spectrus-run.py -f %s.pdb -c %s --d0 %s >> %s" % (pdbid, chain, dvalues[i], res)
        os.system(cmd)
        print(cmd)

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
parser.add_argument("-f", dest="pdbid", help="Input PDBID file")
parser.add_argument("-c", dest="chain", help="Chain")

parser.add_argument("-d", dest="dvalues", type=int, nargs='+', default=[0, 3.5,7], help="Input PDBID file")
options = parser.parse_args()
#options_map = vars(options)

if options.pdbid != None and optins.chain != None:
    model(options.pdbid,  options.chain,  options.dvalues)
