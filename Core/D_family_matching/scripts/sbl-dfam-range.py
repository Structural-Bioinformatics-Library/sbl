#! /usr/bin/env python3

import os
from optparse import OptionParser
import sys
from SBL import Batch_manager
from Batch_manager import *
from joblib import Parallel, delayed


def run_cmd(cmd):
    os.popen(cmd).read()

parser = OptionParser()

parser.add_option("--clustering1", dest="cluster_file_1", type="string", help="Input the file containing the first clustering")
parser.add_option("--clustering2", dest="cluster_file_2", type="string", help="Input the file containing the second clustering")
parser.add_option("-d", "--output_dir", dest="output_dir", type="string", help="Output directory", default=".")
parser.add_option("--diameter", dest="diameter", type="int", help="Maximum diameter in diameter range", default=4)
parser.add_option("--parallel", dest="parallel", type="int", help="Number of cores for parallel computing", default=0)
(options, args) = parser.parse_args()


if not (options.cluster_file_1 and options.cluster_file_2) :
    sys.exit("You must provide two valid clustering files.")
else:

    run_cmds = []
    for d in range(1, options.diameter+1):
        run_cmds.append('mkdir %s/D%s; sbl-cmp-clust-dfam.exe -f %s -f %s --diameter-constraint %s --num-iterations 10000 -d %s/D%s' % (options.output_dir, d, options.cluster_file_1, options.cluster_file_2, d, options.output_dir, d))

    if options.parallel:

        #Run in parallel
        Parallel(n_jobs=options.parallel)(delayed(run_cmd)(cmd) for cmd in run_cmds)


    else:
        for cmd in run_cmds:
            run_cmd(cmd)
