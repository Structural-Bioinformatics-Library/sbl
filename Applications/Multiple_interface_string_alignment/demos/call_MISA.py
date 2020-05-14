import os
import re
import shutil
from collections import defaultdict
#from SBL import Multiple_interface_string_alignment as MISA
import pdb

def create_string_representation(ifile, idir, pdir, odir, rdir, prefix):
    # xfc
    exe   = '../python/sbl-multiple-interface-string-alignment.py'
    exe   = 'python %s' % (shutil.which('sbl-multiple-interface-string-alignment.py'))
    exe = shutil.which('sbl-multiple-interface-string-alignment.py')
    pdb.set_trace()
    cmd   = '%s -odir %s -ifile %s -idir %s -pdir %s -rdir %s -prefix %s --run_intervor' % (exe, odir, ifile, idir, pdir, rdir, prefix)
    print(cmd)
    os.system(cmd)


def main():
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
    create_string_representation(ifile, idir, pdir, odir, rdir, prefix)

main()
