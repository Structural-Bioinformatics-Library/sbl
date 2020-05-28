import os
import re
import shutil
from collections import defaultdict
#from SBL import Multiple_interface_string_alignment as MISA
import pdb
import sys

def create_string_representation(ifile, idir, pdir, odir, rdir, vdir, coloring, prefix, run_intervor, run_vorlume, normalize_b_factor):
    exe = shutil.which('sbl-multiple-interface-string-alignment.py')
    cmd   = '%s -odir %s -ifile %s -idir %s -pdir %s -rdir %s -vdir %s -coloring %s -prefix %s' % (exe, odir, ifile, idir, pdir, rdir, vdir, coloring, prefix )
    if not run_intervor:
        cmd += " --no_intervor"
    if not run_vorlume:
        cmd += " --no_vorlume"
    if normalize_b_factor:
        cmd += " -normalize_b_factor"
    print(cmd)
    os.system(cmd)


def main():
    run_intervor= False
    run_vorlume = False
    normalize_b_factor = True
    results_directory = './results'
    ifile             = './data/ifile.txt'
    idir              = './intervor'
    pdir              = './results/parsing-intervor'
    odir              = './results/string-alignment'
    rdir              = './results/iRMSD'
    vdir              = './vorlume'
    prefix            = 'demo'
    coloring          = 'b_factor'
    for directory in [results_directory, idir, pdir, odir, rdir, vdir]:
        if not os.path.exists(directory):
            cmd = "mkdir %s" % directory
            os.system(cmd)
    create_string_representation(ifile, idir, pdir, odir, rdir, vdir, coloring, prefix, run_intervor, run_vorlume, normalize_b_factor)

main()
