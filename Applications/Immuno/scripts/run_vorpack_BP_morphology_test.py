#!/usr/bin/python

import sys
import os
import subprocess

if len(sys.argv) < 2:
    sys.exit("Usage: %s id_chains.tsv" % sys.argv[0])

exec_path = "/user/smarille/home/projects/proj-soft/sbl/sbl_bin/sbl-vorpack-ABW.exe"
options = "--hetatoms --no-boundary-shell -v -w -l -d"

# with open("/run/netsop/u/sop-nas2a/vol/home_abs/smarille/projects/proj-research/simon-papers/trunk/scripts/IMGT/affinities/test_proteins_paper/affinity_correspondance.tsv", "r") as fh:
with open(sys.argv[1], "r") as fh:
    for line in fh:
        if line.strip() == "" or  line[0] == "#":
            continue
        elts = line.split("\t")
        pdb_id = elts[0].upper()
        pdb_path = "/run/netsop/u/sop-nas2a/vol/home_abs/smarille/projects/proj-research/simon-papers/trunk/scripts/IMGT/affinity_flexibility/test_proteins_paper/structures/"+ pdb_id + ".pdb"
        partner_a = elts[1]
        partner_b = elts[2]
        out_dir = pdb_id +  "_results"
        command = " ".join([exec_path, "-f", pdb_path, 
                            "-P", partner_a, "-P", partner_b, 
                            options, out_dir])

        if os.path.exists(out_dir):
            print("Directory %s already_exists. Skipped." % out_dir)
        else:
            os.makedirs(out_dir)
        print(command)
        subprocess.call(command, shell=True)
    
    


