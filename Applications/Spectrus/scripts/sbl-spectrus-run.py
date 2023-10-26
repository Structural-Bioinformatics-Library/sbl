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
    # nb: keys not set have value None
    def __init__(self, options):
        self.options = options # options map
        if self.options["pdb_fpath"] is None and self.options["msa_fpath"] is None:
            sys.exit("Provide PDB file or MSA file")

        if self.options["pdb_fpath"] and self.options["chain"]  is None:
            sys.exit("Provide the chain id")

        # dssp with filename : toto.pdb -> toto.dssp
        if self.options["dssp"]:
            self.options["dssp_fpath"] = re.sub(".pdb", ".dssp", self.options["pdb_fpath"])

        self.pdb_list = []

    # create a list of tuple [(a/b/c/toto.pdb, toto, chain_id),...]
    def get_pdbChain_list_from_msa_subsec_file(self):
        pdb_chain_re = re.compile("^([a-zA-Z0-9_-]+.pdb)\s+(\w)")

        if self.options["pdb_fpath"] and os.path.exists(self.options["pdb_fpath"]):
            pdb_id = re.sub(".pdb", "", os.path.basename(self.options["pdb_fpath"]))
            self.pdb_list.append( (self.options["pdb_fpath"], pdb_id, self.options["chain"]) )
        #1URZ.pdb A
        #1RER.pdb A
        #...
        elif self.options["msa_subspec"] and os.path.exists(self.options["msa_subspec"]):
            dirname = os.path.dirname(self.options["msa_subspec"])

            lines = open(self.options["msa_subspec"]).readlines()
            for line in lines:
                rem =  pdb_chain_re.search(line.rstrip())
                if rem:
                    pdb_fpath  = dirname+"/"+rem[1]
                    pdb_id = re.sub(".pdb", "", os.path.basename(pdb_fpath))
                    self.pdb_list.append( (pdb_fpath, pdb_id, rem[2]) )
        print("pdb-list here:", self.pdb_list)


    def run(self):

        run = Spectrus_run(self.options)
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
            k_best = run.get_best_k()
            print("\n\nBest value of k:", k_best)

            # quality plot
            qp = run.save_quality_score_plot()
            print("Quality plot dumped " + qp)

            # ['results/test/results_test_DM_10_1_5/cluster_10_1RER_A.txt\n', 'results/test/results_test_DM_10_1_5/cluster_10_1SVB_A.txt\n',...]
            # [(a/b/c/toto.pdb, toto, chain_id),...]
            self.get_pdbChain_list_from_msa_subsec_file()
            for (pdb_fp, pdb_id, chain) in self.pdb_list:
                pdb_chain = "%s_%s" % (re.sub(".pdb", "", pdb_id), chain)
                cmd = "ls %s/cluster_*%s.txt" % (odirp, pdb_chain)
                my_clusters = os.popen(cmd).readlines()
                visu = Spectrus_VMD_visu(odirp, pdb_fp, pdb_id, chain, my_clusters, k_best)

            print("--- Spectrus-run.py analysis done\n")



#i################################################################################

parser = argparse.ArgumentParser(description='My parser')

# todo: MSA ... several pdb files needed

parser.add_argument("--pdb-fpath",  dest="pdb_fpath", help="Input PDB file")
parser.add_argument("--dssp-fpath", dest="dssp_fpath", help="Input DSSP file")
parser.add_argument("--dssp", action="store_true", dest="dssp", default=False, help="Use as dssp file the pdb-filename with dssp suffix")

parser.add_argument("--msa-fpath",   dest="msa_fpath", help="Input MSA file")
parser.add_argument("--msa-subspec-fpath", dest="msa_subspec_fpath", help="File containing a list of PDB/mmCIF plus chains--subset of the MSA")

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
options_map = vars(options) # conversion to dictionary ... if {} needed
# proj   = Project(options)
proj   = Project(options_map)

proj.run()
