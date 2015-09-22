#!/usr/bin/python

import sys
import os
import subprocess
import PDB_complex_to_unbound_partners_matchings as cup_match
"""
Runs various SBL programs to data to be analysed in the context of affinity prediction
"""


#i################################################################################
# Command-line, checks and globals

# PDB_stucture_MAP_reordered_modif.out,  eisenberg_solvation_parameters.txt
if len(sys.argv) < 3:
    sys.exit("Usage: %s id_chains.tsv solvation_parameters_file.txt" % sys.argv[0])


HOME = os.environ["HOME"]
EXEC_DIR = os.environ["SBL_BIN_DIR"]
PDB_DIR = os.path.join(HOME, "/projects/proj-research/simon-papers/trunk/affinity/data/structures/")

if len(sys.argv) == 4:
    PDB_DIR = sys.argv[3].strip()
    print("User-specified PDB directory: %s" % PDB_DIR)


# see the SBL's doc (1 = All, 2 = forbidden, 3 = None, 4 = Max, 5 = min)
OCCUPANCY_POLICY_INDEX = 4

solv_fpath = sys.argv[2]
solv_fname1 = os.path.splitext(os.path.basename(solv_fpath))[0]

bound_execs = [ "sbl-vorshell-bp-ABW-atomic.exe",
                "sbl-vorlume-pdb-whole-output.exe",
                "sbl-vorlume-pdb.exe",
                "sbl-intervor-ABW-atomic.exe"]

unbound_execs = ["sbl-vorlume-pdb-whole-output.exe",
                 "sbl-vorlume-pdb.exe"]

bound_options = [ "--load-chains _PARTS1__PARTS2_ -P _PARTS1_ -P _PARTS2_ --no-boundary-shell -v -l --hetatoms -p %s --volume --packing" % \
                  OCCUPANCY_POLICY_INDEX,
                  
                  "--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --annotations-file %s -o %s%s -p %s" % \
                  (solv_fpath, "sbl-vorlume_", solv_fname1, OCCUPANCY_POLICY_INDEX),
                  
                  "--load-chains _PARTS1__PARTS2_ --hetatoms -v -l -o %s_water -p %s" % \
                  ("sbl-vorlume_", OCCUPANCY_POLICY_INDEX),

                  "--load-chains _PARTS1__PARTS2_ -P _PARTS1_ -P _PARTS2_ -v -l --hetatoms -p %s --extra-interfaces" % \
                  OCCUPANCY_POLICY_INDEX
]

unbound_options = [ "--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --annotations-file %s -o %s%s -p %s" % \
                    (solv_fpath, "sbl-vorlume_", solv_fname1, OCCUPANCY_POLICY_INDEX),
                    
                    "--load-chains _PARTS1__PARTS2_ --hetatoms -v -l -o %s_water -p %s" % \
                    ("sbl-vorlume_", OCCUPANCY_POLICY_INDEX)
]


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

        complex_pdb_file_path = os.path.join(PDB_DIR, complex_pdb_id + ".pdb")
        unbound_receptor_pdb_path = os.path.join(PDB_DIR, unbound_partners_pdb_ids[0] + ".pdb")
        unbound_receptor_chains = unbound_partners_chains[0]
        unbound_ligand_pdb_path = os.path.join(PDB_DIR, unbound_partners_pdb_ids[1] + ".pdb")
        unbound_ligand_chains = unbound_partners_chains[1]

        out_dir = os.getcwd() + "/%s_%s_%s" % (complex_pdb_id, bound_partner_r_chains, bound_partner_l_chains)
        if os.path.exists(out_dir):
            print("Directory %s already_exists. Skipped." % out_dir)
            continue
        else:
            os.makedirs(out_dir)

        print("#i################################################################################")
        print(complex_pdb_id)

        option_alternates = ""
        # manually curated alternate conformations
        if complex_pdb_id == "1AY7":
            option_alternates = "-a A"
        elif complex_pdb_id == "1DQJ":
            option_alternates = "-a A"
        elif complex_pdb_id == "1R0R":
            option_alternates = "-a A"
        elif complex_pdb_id == "1XD3":
            option_alternates = "-a A"
        elif complex_pdb_id == "2HQS":
            option_alternates = "-a A"
        elif complex_pdb_id == "2O3B":
            option_alternates = "-a A"
        elif complex_pdb_id == "2UUY":
            option_alternates = "-a A"
        elif complex_pdb_id == "2WPT":
            option_alternates = "-a A"
            
        
        # multiple program on the bound complex
        for (ex, opts) in zip(bound_execs, bound_options):
            options_instance = opts.replace("_PARTS1_", bound_partner_r_chains).replace("_PARTS2_", bound_partner_l_chains)
            options_instance +=  " " + option_alternates
            command = " ".join([os.path.join(EXEC_DIR, ex), "-f", complex_pdb_file_path, options_instance, "-d", out_dir])
            print(command)
            subprocess.call(command, shell=True)

        # process unbound forms ("receptor" + "ligand")
        for (pdb_id, chains) in zip(unbound_partners_pdb_ids, unbound_partners_chains):
            pdb_path = os.path.join(PDB_DIR + pdb_id + ".pdb"
            for (ex, opts) in zip(unbound_execs, unbound_options):
                options_instance = opts.replace("_PARTS1_", chains).replace("_PARTS2_", "")
                options_instance +=  " " + option_alternates
                sub_out_dir = "%s/%s_%s" % (out_dir, pdb_id, chains)
                if not os.path.isdir(sub_out_dir):
                    os.makedirs(sub_out_dir)
                command = " ".join([os.path.join(EXEC_DIR, ex), "-f", pdb_path, options_instance, 
                                    "-d", sub_out_dir])
                print(command)
                subprocess.call(command, shell=True)

        # NB: parameter "occ" occupancy policy < 1" see
        # SBL::Models::PDB_file_loader
        receptor_matcher = cup_match.PDB_complex_to_unbound_partners_matcher(complex_pdb_file_path,
                                                                             unbound_receptor_pdb_path,
                                                                             bound_partner_r_chains,
                                                                             unbound_receptor_chains,
                                                                             out_dir, occ=OCCUPANCY_POLICY_INDEX,
                                                                             tod=os.path.join(out_dir, "_tmp_receptor"))
        receptor_matcher.write_matchings_files()

        ligand_matcher = cup_match.PDB_complex_to_unbound_partners_matcher(complex_pdb_file_path,
                                                                           unbound_ligand_pdb_path,
                                                                           bound_partner_l_chains,
                                                                           unbound_ligand_chains, 
                                                                           out_dir, occ=OCCUPANCY_POLICY_INDEX,
                                                                           tod=os.path.join(out_dir, "/_tmp_ligand_mod"))
        ligand_matcher.write_matchings_files()
