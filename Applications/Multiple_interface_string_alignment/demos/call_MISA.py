#!/usr/bin/python3
import os
import subprocess
import re
import shutil
from collections import defaultdict

exe        = shutil.which('sbl-misa-v1.py')
print(exe)
if not exe: # if exe == None
    print('sbl-misa.py not in your PATH')
ifile              = './RBD-ACE2-cmp/ifile-misa.txt'
prefix_dir         = './RBD-ACE2-cmp' # To append at the beginning
prefix             = 'demo-misa-1' # To append at the beginning of the output files
verbose            = '0'
normalize_b_factor = '2' # Normalization with only respect to the displayed residues
cmd                = '%s -ifile %s -prefix_dir %s -prefix %s --verbose %s -normalize_b_factor %s --no_vorlume --no_intervor' % (exe, ifile, prefix_dir, prefix, verbose, normalize_b_factor)
print(cmd)
os.system(cmd)
