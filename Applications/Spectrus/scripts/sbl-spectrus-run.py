#! /usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

from os import path
import pdb
import sys

from SBL import Spectrus_dataset
from Spectrus_dataset import Spectrus_dataset
from SBL import Spectrus_run
from Spectrus_run import Spectrus_options_map, Spectrus_run

from SBL import Spectrus_VMD_visu
from Spectrus_VMD_visu import Spectrus_VMD_visu

#  ./sbl-spectrus.exe --result_dir res-AF-Q9UJ70-F1-model -f AF-Q9UJ70-F1-model_v4.pdb --load-chains A --ncov-max-dist 10 --mode ENM
#datasets_path = os.environ.get("SBL_DIR")  +"/Applications/Spectrus/data/datasets"
# my_pdb_file_path = "AF-Q9UJ70-F1-model_v4.pdb"

class Project:
    def __init__(self, options):
        self.options = options
        if self.options.pdb_fname is None and self.options.msa_file is None:
            sys.exit("Provide PDB file or MSA file")

        if self.options.pdb_fname and self.options.chain  is None:
            sys.exit("Provide the chain id")

        # dssp with filename : toto.pdb -> toto.dssp
        if self.options.dssp:
            self.options.dssp_fname = re.sub(".pdb", ".dssp", self.options.pdb_fname)

    def run(self):
        # create one dataset with the data file passed
        ds =   Spectrus_dataset(
            name = "test",
            full_name = "test",
            pdb_file_path = self.options.pdb_fname,
            chain = self.options.chain,
            msa_file_path = self.options.msa_file,
            msa_file_subspec = self.options.msa_subspec,
            dssp_file_path = self.options.dssp_fname
        )

        om = Spectrus_options_map()
        om.set("exp_path", path.join("results", ds.get_name()))
        om.set("dataset",  ds)
        om.set("mode",  self.options.mode)

        om.set("stiffness-mode",  self.options.stiffness_mode)
        om.set("ncov-mode",  self.options.ncov_mode)

        om.set("stiffness-cov", self.options.stiffness_cov)
        om.set("stiffness-ncov", self.options.stiffness_ncov)
        om.set("stiffness-hbond", self.options.stiffness_hbond)

        om.set("ncov-max-dist", self.options.ncov_max_dist)
        om.set("sim-max-dist",       self.options.sim_max_dist)


        if self.options.dssp_fname is not None:
            om.set("dssp", True)


        run = Spectrus_run(om)
        # odirn = run.get_odir_name() # filename
        odirp = run.get_odir_path()   # directory

        if not path.exists(odirp):
            os.system("mkdir -p" + odirp)

        with open(path.join(odirp,"error_lo1g_runs.txt"),"w") as error_f:
            command = run.get_command()
            print(run.dump_command_line())
            p = subprocess.Popen(command,stderr = error_f)
            p_status = p.wait()

            print("\n+++ Spectrus-run.py analysis...\n")

            # best clustering
            ref_clustering = run.get_best_clustering()
            k_ref = run.get_best_k()
            print("\n\nBest value of k:", k_ref)

            # quality plot
            qp = run.save_quality_score_plot()
            print("Quality plot dumped " + qp)

            cmd = "ls %s/cluster_*.txt" % odirp
            clusters = os.popen(cmd).readlines()
            visu = Spectrus_VMD_visu(odirp, self.options.pdb_fname, self.options.chain, clusters)

            print("--- Spectrus-run.py analysis done\n")

            # dump the command to view the best result
            cluster = clusters[0]
            best = "%s/vmd-cluster_%d.vmd" % (os.path.split(cluster)[0], k_ref)
            cmd = "vmd -e %s" % best
            print(cmd)

#i################################################################################

parser = argparse.ArgumentParser(description='My parser')

# todo: MSA ... several pdb files needed

parser.add_argument("-f", "--pdb-filename",  dest="pdb_fname", help="Input PDB file")
parser.add_argument("--dssp-fname", dest="dssp_fname", help="Input DSSP file")
parser.add_argument("--dssp", action="store_true", dest="dssp", default=False, help="Use as dssp file the pdb-filename with dssp suffix")

parser.add_argument("--msa-file",   dest="msa_file", help="Input MSA file")
parser.add_argument("--msa-subspec", dest="msa_subspec", help="File containing a list of PDB/mmCIF plus chains--subset of the MSA")

parser.add_argument("--load-chains",      dest="chain",     help="Chain of interest")

parser.add_argument("--mode",  default="DM",    dest="mode",     help="Mode: ENM DM MSA")
parser.add_argument("--stiffness-mode",  dest="stiffness_mode",  default="max", help="Stiffness mode: sum max")
parser.add_argument("--ncov-mode",       dest="ncov_mode",      default="soft", help="Stiffness mode: hard soft")

parser.add_argument("--stiffness-cov",  dest="stiffness_cov",    type=float, default=10, help="Stiffness for COV contcts")
parser.add_argument("--stiffness-ncov", dest="stiffness_ncov",    type=float, default=1, help="Stiffness for  NCOV contcts")
parser.add_argument("--stiffness-hbond",  dest="stiffness_hbond", type=float, default=5, help="Stiffness for HBonds")
parser.add_argument("--ncov-max-dist", dest="ncov_max_dist",    type=float, default=8, help="Max distance for NCOV contacts")
parser.add_argument("--sim-max-dist", dest="sim_max_dist",    type=float, default=10, help="Max  distance for similarity threshold")

options = parser.parse_args()
# options = vars(options) # conversion to dictionary ... if {} needed
proj   = Project(options)
proj.run()
