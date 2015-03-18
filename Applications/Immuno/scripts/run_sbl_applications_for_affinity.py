#!/usr/bin/python

import sys
import os
import subprocess
import PDB_complex_to_unbound_partners_matchings as cup_match
"""
Runs various SBL programs to data to be analysed in the context of affinity prediction
"""

# DONOTRUN: check everything beforehands :)

#i################################################################################
# Command-line, checks and globals


# PDB_stucture_MAP_reordered_modif.out,  eisenberg_solvation_parameters.txt
if len(sys.argv) < 3:
    sys.exit("Usage: %s id_chains.tsv solvation_parameters_file.txt" % sys.argv[0])

HOME = os.environ["HOME"]
EXEC_DIR = os.environ["SBL_BIN_DIR"] + "/"
PDB_DIR = HOME + "/projects/proj-research/simon-papers/trunk/scripts/IMGT/affinity_flexibility/affinity/structures/"

sbl_execs = [ "sbl-vorpack-ABW.exe", "sbl-vorlume-pdb-whole-output.exe" ]
solv_fname1 = os.path.splitext(os.path.basename(sys.argv[2]))[0]
# NB -p 3: forbid atom with occupancy < 1
options = [ "--load-chains _PARTS1__PARTS2_ -P _PARTS1_ -P _PARTS2_ --no-boundary-shell -v -l --hetatoms -p 3", 
            "--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --solvation-parameters %s -o %s%s -p 3" % (sys.argv[2], "sbl-vorlume_", solv_fname1) ] 


#i################################################################################
# main

with open(sys.argv[1], "r") as fh:
    for line in fh:
        if line.strip() == "" or  line[0] == "#":
            continue

        elts = line.split("\t")
        complex_pdb_id = elts[0].upper()

        bound_partner_r_chains = elts[1]
        bound_partner_l_chains = elts[3]
        # (receptor, ligand)
        unbound_partners_pdb_ids = (elts[6], elts[9])
        unbound_partners_chains = (elts[7], elts[10])

        complex_pdb_file_path = PDB_DIR + complex_pdb_id + ".pdb"   
        unbound_receptor_pdb_path = PDB_DIR + unbound_partners_pdb_ids[0] + ".pdb"   
        unbound_receptor_chains = unbound_partners_chains[0]
        unbound_ligand_pdb_path = PDB_DIR + unbound_partners_pdb_ids[1] + ".pdb"   
        unbound_ligand_chains = unbound_partners_chains[1]

        out_dir = "%s_%s_%s" % (complex_pdb_id, bound_partner_r_chains, bound_partner_l_chains)
        if os.path.exists(out_dir):
            print("Directory %s already_exists. Skipped." % out_dir)
            continue
        else:
            os.makedirs(out_dir)

        print("#i################################################################################")
        print(complex_pdb_id)


        # multiple program on the bound complex
        for (ex, opts) in zip(sbl_execs, options):
            options_instance = opts.replace("_PARTS1_", bound_partner_r_chains).replace("_PARTS2_", bound_partner_l_chains)
            command = " ".join([EXEC_DIR + ex, "-f", complex_pdb_file_path, options_instance, "-d", out_dir])
            print(command)
            subprocess.call(command, shell=True)

        # process unbound forms ("receptor" + "ligand")
        for (pdb_id, chains) in zip(unbound_partners_pdb_ids, unbound_partners_chains):
            pdb_path = PDB_DIR + pdb_id + ".pdb"
            for i in range(1,len(sbl_execs)):
                options_instance = options[i].replace("_PARTS1_", chains).replace("_PARTS2_", "")
                sub_out_dir = "%s/%s_%s" % (out_dir, pdb_id, chains)
                if not os.path.isdir(sub_out_dir):
                    os.makedirs(sub_out_dir)
                command = " ".join([EXEC_DIR + sbl_execs[i], "-f", pdb_path, options_instance, 
                                    "-d", sub_out_dir])
                print(command)
                subprocess.call(command, shell=True)

        # NB: here the last parameter stands for "remove all atoms
        # with occupancy < 1" see SBL::Models::PDB_file_loader
        receptor_matcher = cup_match.PDB_complex_to_unbound_partners_matcher(complex_pdb_file_path,
                                                                             unbound_receptor_pdb_path,
                                                                             bound_partner_r_chains,
                                                                             unbound_receptor_chains,
                                                                             out_dir, occ=3)
        receptor_matcher.write_matchings_files()

        ligand_matcher = cup_match.PDB_complex_to_unbound_partners_matcher(complex_pdb_file_path,
                                                                           unbound_ligand_pdb_path,
                                                                           bound_partner_l_chains,
                                                                           unbound_ligand_chains, 
                                                                           out_dir, occ=3)
        ligand_matcher.write_matchings_files()
