import os
import re
import shutil
from collections import defaultdict
#from SBL import Multiple_interface_string_alignment as MISA
import pdb
import sys

def create_string_representation(ifile, idir, pdir, odir, rdir, prefix,run_intervor):
    exe = shutil.which('sbl-multiple-interface-string-alignment.py')
    cmd   = '%s -odir %s -ifile %s -idir %s -pdir %s -rdir %s -prefix %s' % (exe, odir, ifile, idir, pdir, rdir, prefix)
    if not run_intervor:
        cmd += " --no_intervor"
    print(cmd)
    sys.exit()
    os.system(cmd)


def main():
    run_intervor=False
    results_directory = './results'
    ifile             = './data/ifile.txt'
    idir              = './intervor'
    pdir              = './results/parsing-intervor'
    odir              = './results/string-alignment'
    rdir              = './results/iRMSD'
    prefix            = 'demo'
    for directory in [results_directory, idir, pdir, odir, rdir]:
        if not os.path.exists(directory):
            cmd = "mkdir %s" % directory
            os.system(cmd)
    create_string_representation(ifile, idir, pdir, odir, rdir, prefix,run_intervor)

main()
