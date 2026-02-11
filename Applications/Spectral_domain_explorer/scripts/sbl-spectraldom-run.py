#!/usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

from os import path
import pdb
import sys

from SBL import Spectraldom_dataset
from SBL.Spectraldom_dataset import Spectraldom_dataset
from SBL import Spectraldom_run
from SBL.Spectraldom_run import Spectraldom_run

from SBL import SBL_PDB_toolbox
from SBL.SBL_PDB_toolbox  import SBL_PDB_toolbox

from SBL import Spectraldom_VMD_DFAM
from SBL.Spectraldom_VMD_DFAM import Spectraldom_VMD_DFAM

#  ./sbl-spectraldom.exe --result_dir res-AF-Q9UJ70-F1-model -f AF-Q9UJ70-F1-model_v4.pdb --load-chains A --ncov-max-dist 10 --mode ENM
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

        self.pdb_list = []

    # create a list of tuple [(a/b/c/toto.pdb, toto, chain_id),...]
    def get_pdbPath_pdbId_chain_list(self):
        pdb_chain_re = re.compile(r"^([/a-zA-Z0-9_-]+\.pdb)\s+(\w)")


        if self.options["pdb_fpath"] != None and os.path.exists(self.options["pdb_fpath"]):
            pdb_id = re.sub(r"\.(pdb|cif)$", "", os.path.basename(self.options["pdb_fpath"]))
            self.pdb_list.append( (self.options["pdb_fpath"], pdb_id, self.options["chain"]) )
        #1URZ.pdb A
        #1RER.pdb A
        #...
        elif self.options["structures_fpath"] != None and os.path.exists(self.options["structures_fpath"]):
            dirname = os.path.dirname(self.options["structures_fpath"])
            if dirname == "":
                dirname = "."

            lines = open(self.options["structures_fpath"]).readlines()
            for line in lines:
                rem =  pdb_chain_re.search(line.rstrip())
                if rem:
                    if "/" in rem[1]:
                        pdb_fpath  = rem[1]
                    else:
                        pdb_fpath  = dirname+"/"+rem[1]

                    pdb_id = re.sub(r"\.(pdb|cif)$", "", os.path.basename(pdb_fpath))
                    self.pdb_list.append( (pdb_fpath, pdb_id, rem[2]) )
        print("pdb-list here:", self.pdb_list)


    def run(self):
        run = Spectraldom_run(self.options)
        # odirn = run.get_odir_name() # filename
        odirp = run.get_odir_path()   # directory
        resids = run.get_resids()
        # Do not consider partitions that are on average smaller than a SS element
        kmax_shading = min(self.options["kmax"], int(len(resids)/35))
        print( f"kmax-shading to avoid over-segmentation {kmax_shading}")
        if not path.exists(odirp):
            os.system("mkdir -p" + odirp)

        with open(path.join(odirp,"error_lo1g_runs.txt"),"w") as error_f:
            command = run.get_command()
            print(run.dump_command_line())

            # run -- true if mode == run or all
            if self.options["run_mode"] != "stats":
                p = subprocess.Popen(command,stderr = error_f)
                p_status = p.wait()

            # stats -- true if mode == stats or all
            if self.options["run_mode"] != "run":
                print("\n")
                print("#i################################################################################")
                print("+++ Spectraldom-run.py analysis...")
                print("#i################################################################################")
                # best clustering
                k_values = run.get_best_k() # todo: local max
                best_clusterings = run.get_clusterings_for_k_values(k_values)
                print("K values for local maxima:", k_values)
                print("\nBest clusterings are:", best_clusterings)

                # QUALITY PLOT
                qp = run.save_quality_score_plot(k_shading=kmax_shading)
                print("\n=== Quality plot dumped:\n\t okular " + qp)
                if self.options["view_qp"]:
                    cmd = "okular " + qp
                    os.system (cmd)

                # COMMAND to run sbl-rmsd-flexible-proteins-kpax.exe
                # ['results/test/results_test_DM_10_1_5/cluster_10_1RER_A.txt\n', 'results/test/results_test_DM_10_1_5/cluster_10_1SVB_A.txt\n',...]
                # [(a/b/c/toto.pdb, toto, chain_id),...]
                cmd_align = "sbl-rmsd-flexible-proteins-kpax.exe "
                self.get_pdbPath_pdbId_chain_list()
                for (pdb_fp, pdb_id, chain) in self.pdb_list:
                    pdb_chain = "%s_%s" % (re.sub(r"\.(pdb|cif)$", "", pdb_id), chain)
                    cmd = "ls %s/spectraldom-clustering-%s-*k*.txt" % (odirp, pdb_id)
                    my_clusters = os.popen(cmd).readlines()
                    assert(len(my_clusters)>0)
                    visu = Spectraldom_VMD_DFAM(odirp, pdb_fp, pdb_id, chain, my_clusters, k_values)
                    cmd_align += visu.get_combined_rmsd_args()
                print("--- Spectraldom-run.py analysis done\n")
                print("\n=== (rmsdcomb) Command to run the combined RMSD calculation:\n", cmd_align)

                # COMMAND to run sbl-cmp-clust-dfam.exe
                print("\n=== (dfam) Command to run DFAM on pairs of consecutive local maxima")
                dfam_files = visu.get_dfam_files()
                for i in range(0, len(dfam_files)-1):
                    cmd =  "sbl-cmp-clust-dfam.exe -f %s -f %s" % (dfam_files[i], dfam_files[i+1])
                    cmd += " --diameter-constraint 2 --num-iterations 100" #  -d results-2"
                    print(cmd)

                # edo: you can call Postprocessing here
                # if self.options.postproces:
                #    Postprocesing(odirp)




#i################################################################################

parser = argparse.ArgumentParser(description='My parser', formatter_class=argparse.ArgumentDefaultsHelpFormatter)


parser.add_argument("--dssp-fpath", dest="dssp_fpath", help="Input DSSP file")
parser.add_argument("--sse", dest="sse", action="store_true", default=True, help="Use SSE info from PDB file for h-bonds")


parser.add_argument("-f", "--pdb-fpath",   dest="pdb_fpath", help="PDB/mmCIF filepath")
parser.add_argument("-c", "--load-chains", dest="chain",     help="Chain of the PDB or mmCIF file to be processed")

parser.add_argument("--mode",  default="DM",    dest="mode",     help="Mode: ENM DM MSA")
parser.add_argument("--msa-fpath",   dest="msa_fpath", help="Filepath for the multiple sequence alignment in fasta format")
parser.add_argument("--structures-fpath", dest="structures_fpath", help="Filepath of the file containing a list of pairs filepath of PDB/mmCIF file + associated chain")

parser.add_argument("--dmax-contacts", dest="dmax_contacts",    type=float, default=8, help="Dmax distance for non covalent contacts")
parser.add_argument("--stiffness-cov",  dest="stiffness_cov",    type=float, default=10, help="Stiffness for covalent contacts")
parser.add_argument("--stiffness-ncov", dest="stiffness_ncov",    type=float, default=1, help="Stiffness for non-covalent covalent contacts")
parser.add_argument("--stiffness-hbond",  dest="stiffness_hbond", type=float, default=0.5, help="Stiffness for hydrogen bonds")
parser.add_argument("--stiffness-mode",  dest="stiffness_mode",  default="max", help="Stiffness mode: sum max")

parser.add_argument("--dzero",     type=float, default=4.5, dest="dzero",     help="Distance d0 used to soften the stiffnesses")

parser.add_argument("--kmin",  dest="kmin", type=int, default=2, help="Min num of clusters")
parser.add_argument("--kmax",  dest="kmax", type=int, default=10, help="Max num of clusters")

parser.add_argument("--output-dir", dest="output_dir", help="Output directory -- created from options if void")

parser.add_argument("--run-mode",  default="all",    dest="run_mode",     help="Run mode: run stats all")
parser.add_argument("-v", "--view-qp", action="store_true", default=False, dest="view_qp",     help="View quality plot")

parser.add_argument("--post", action="store_true", default=False, dest="postprocess",   help="Apply postprocessing to reduce fragmentation")

options = parser.parse_args()
options_map = vars(options)
proj   = Project(options_map)

proj.run()
