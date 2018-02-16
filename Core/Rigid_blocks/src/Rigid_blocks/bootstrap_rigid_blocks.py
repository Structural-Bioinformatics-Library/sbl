#! /usr/bin/python
#Bootstrapping the rigid blocks algo
import os
from optparse import OptionParser

def run_initial_rigid_blocks(pdb, chains, num_iter):

    mkdir_cmd = "mkdir bootstrap_0"
    rblox_cmd = "sbl-structural-motifs-rigid.exe -f %s -f %s --load-chains %s --load-chains %s -v -l -p 3 --no-water --no-popup --num-iter %s" % (pdb[0], pdb[1], chains[0], chains[1], num_iter)

    os.popen(mkdir_cmd).read()
    os.chdir("bootstrap_0")
    os.popen(rblox_cmd).read()
    os.chdir("..")

def run_rigid_blocks_bootstrap_step(pdb, chains, num_iter, bootstrap_step):

    mkdir_cmd = "mkdir bootstrap_%s" % bootstrap_step

    rblox_cmd = "sbl-structural-motifs-rigid.exe -f %s -f %s --load-chains %s --load-chains %s -v -l -p 3 --no-water --no-popup --num-iter %s --alignment-file ../bootstrap_%s/sbl-rigid-blocks__final_alignment.txt" % (pdb[0], pdb[1], chains[0], chains[1], num_iter, (bootstrap_step - 1))

    os.popen(mkdir_cmd).read()
    os.chdir("bootstrap_%s" % bootstrap_step)
    os.popen(rblox_cmd).read()
    os.chdir("..")

def run_bootstrap_rigid_blocks(pdb, chains, num_iter, bootstrap):

    run_initial_rigid_blocks(pdb, chains, num_iter)

    for i in range(1, bootstrap+1):
        run_rigid_blocks_bootstrap_step(pdb, chains, num_iter, i)

parser = OptionParser()

parser.add_option("-f", "--pdb-file", dest="pdb", action="append", type="string", help="PDB file")
parser.add_option("--load-chains", dest="chains", action="append", type="string", help="Chains")
parser.add_option("-i", "--num-iter", dest="num_iter", type="int", help="Number of alignment iterations", default=1)
parser.add_option("-b", "--bootstrap", dest="bootstrap", type="int", help="Number of bootstrap iterations", default=1)

(options, args) = parser.parse_args()

if len(options.pdb) <> 2:
    sys.exit("You must provide exactly 2 pdb files.")
elif len(options.chains) <> 2:
    sys.exit("You must provide exactly 2 loaded chains.")
else:
    run_bootstrap_rigid_blocks(options.pdb, options.chains, options.num_iter, options.bootstrap)
