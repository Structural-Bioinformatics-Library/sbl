#!/usr/bin/python

import sys
import os
import subprocess

# PDB_stucture_MAP_reordered.out
if len(sys.argv) < 2:
    sys.exit("Usage: %s id_chains.tsv" % sys.argv[0])

exec_dir = "/user/smarille/home/projects/proj-soft/sbl/sbl_bin/"
pdb_dir = "/user/smarille/home/projects/proj-research/simon-papers/trunk/scripts/IMGT/affinity_flexibility/affinity/structures/"
execs = ("sbl-vorpack-ABW.exe",
         "sbl-vorlume-pdb-whole-output.exe")#,
         #"sbl-intervor-ABW-atomic.exe")
options = ("-P _PARTS1_ -P _PARTS2_ --hetatoms --no-boundary-shell -v -w -l", 
           "--load-chains _PARTS1__PARTS2_ --hetatoms -v -w -l")#,
           #"-P _PARTS1_ -P _PARTS2_ --extra-interfaces --hetatoms -v -w -l")

# affinity_correspondance.tsv
with open(sys.argv[1], "r") as fh:
    for line in fh:
        if line.strip() == "" or  line[0] == "#":
            continue

        elts = line.split("\t")
        complex_pdb_id = elts[0].upper()
        bound_partner_a_chains = elts[1]
        bound_partner_b_chains = elts[3]
        unbound_partners_pdb_ids = (elts[6], elts[9])
        unbound_partners_chains = (elts[7], elts[10])

        # process complex
        complex_pdb_path = pdb_dir + complex_pdb_id + ".pdb"
        
        out_dir = "%s_%s_%s" % (complex_pdb_id, bound_partner_a_chains, bound_partner_b_chains)
        if os.path.exists(out_dir):
            print("Directory %s already_exists. Skipped." % out_dir)
            continue
        else:
            #pass
            os.makedirs(out_dir)
        for (ex, opts) in zip(execs, options):
            options_instance = opts.replace("_PARTS1_", bound_partner_a_chains).replace("_PARTS2_", bound_partner_b_chains)
            command = " ".join([exec_dir + ex, "-f", complex_pdb_path, options_instance, "-d", out_dir])
            print(command)
            subprocess.call(command, shell=True)

        # process unbound forms
        for (pdb_id, chains) in zip(unbound_partners_pdb_ids, unbound_partners_chains):
            pdb_path = pdb_dir + pdb_id + ".pdb"
            options_instance = options[1].replace("_PARTS1_", chains).replace("_PARTS2_", "")
            sub_out_dir = "%s/%s_%s" % (out_dir, pdb_id, chains)
            if not os.path.isdir(sub_out_dir):
                os.makedirs(sub_out_dir)
            command = " ".join([exec_dir + execs[1], "-f", pdb_path, options_instance, 
                                "-d", sub_out_dir])
            print(command)
            subprocess.call(command, shell=True)

        # get the atom matchings between bound and unbound form
        for i in length
    
    


