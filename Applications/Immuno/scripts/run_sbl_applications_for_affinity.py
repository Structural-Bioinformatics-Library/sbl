#!/usr/bin/python

import sys
import os
import subprocess
import complex_to_unbound_partners_matchings as cup_match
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
options = [ "--load-chains _PARTS1__PARTS2_ -P _PARTS1_ -P _PARTS2_ --no-boundary-shell -v -l --hetatoms", 
            "--load-chains _PARTS1__PARTS2_ --hetatoms -v -l --no-water --solvation-parameters %s -o %s%s" % (sys.argv[2], "sbl-vorlume_", solv_fname1) ] 

"""
# get an unbuffered stdout to cope with the unbuffered output of the
# c++ code
unbuffered_std_out = os.fdopen(sys.stdout.fileno(), 'w', 0)
sys.stdout.close()
sys.stdout = unbuffered_std_out

if "SBL_BIN_DIR" in os.environ:
    EXEC_DIR = os.environ["SBL_BIN_DIR"] + "/"
else:
    sys.exit("Error: environment variable $SBL_BIN_DIR is not set")

if "SBL_DIR" in os.environ:
    sbl_dir = os.environ["SBL_DIR"] + "/"
else:
    sys.exit("Error: environment variable $SBL_DIR is not set")

home = os.environ["HOME"] + "/"

align_exec = "align_PDB_sequences.exe"
needle_path = sbl_dir + "Applications/Immuno/src/protein_sequence_alignment/EMBOSS-6.6.0/emboss/needle"
id_matrix_path = sbl_dir + "Applications/Immuno/src/protein_sequence_alignment/id_matrix.txt"

#i################################################################################
# checks

for exe in sbl_execs:
    exe_path = EXEC_DIR + exe
    if not os.path.isfile(exe_path):
        exit("Could not find executable %s" % exe_path)

exe_path =  EXEC_DIR + align_exec
if not os.path.isfile(exe_path):
    exit("Could not find alignment executable %s" % exe_path)


#i################################################################################
# functions
def run_align(pdb_id1, pdb_id2, chain1, chain2, outdir, prefix):
    pdb_path_b = PDB_DIR + pdb_id1 + ".pdb"
    pdb_path_u = PDB_DIR + pdb_id2 + ".pdb"
    command = " ".join([EXEC_DIR + align_exec, "-f", pdb_path_b, "-f", pdb_path_u,
                       "--load-chains", chain1, "--load-chains", chain2, "-x", needle_path,
                        "--matrix", id_matrix_path, "--output-dir-and-prefix", outdir + "/" + prefix,
                        "--gapopen 10"])
    print("")
    print(command)
    print("")
    subprocess.call(command, shell=True)
    
def run_combinations_align(pdb_id1, pdb_id2, chains1, chains2, outdir, prefix):
    fname_nb = 0
    # which chains have already been put together
    used_complex_chains = set()
    atom_suffix = "atom_matchings.txt"
    residue_suffix = "residue_matchings.txt"

    # try all combinations of chains
    for c1 in chains1:
        identities = {}
        for c2 in chains2:
            tmp_prefix = "_tmp_%s_%s_" % (c1, c2)
            tmp_fprefix = outdir + "/" + tmp_prefix
            tmp_fpath = tmp_fprefix + atom_suffix
            # DEBUG
            # print(tmp_fprefix)

            run_align(pdb_id1, pdb_id2, c1, c2, outdir, tmp_prefix)
            # get the identity
            with open(tmp_fpath) as fh:
                for line in fh:
                    if line[0] == '#':
                        identity = float(line.strip().split(" ")[2])
                        identities[(identity, tmp_fpath)] = (c1, c2)
                        break

        # it's OK to match several chains of the complex to the same
        # unbound chain (e.g. homo-multiermers) but not to match
        # several unbound chains to the same chain in the complex
        # (because different binding modes may yield different
        # changes)

        # rename and keep file with highest identities
        identities_sorted = sorted([(x, identities[x]) for x in identities], 
                                   key=lambda x: x[0][0], reverse=True)
        for elt in identities_sorted:
            if elt[1][0] not in used_complex_chains:
                used_complex_chains.add(elt[1][0])
                max_atom_fpath = elt[0][1]
                break
        # DEBUG
        print(identities_sorted)
        print("MATCHED CHAINS: %s " % max_atom_fpath)
        
        max_residue_fpath = max_atom_fpath.replace("atom", "residue")
        # atom_out_fpath = out_dir + "/" + prefix +  atom_suffix
        atom_out_fpath = max_atom_fpath.replace("_tmp_", prefix)
        # residue_out_fpath = out_dir + "/" + prefix + residue_suffix
        residue_out_fpath = max_residue_fpath.replace("_tmp_", prefix)
        
        # while os.path.isfile(out_fpath):
        #    out_fpath = out_dir + "/" + prefix[:-4] + "_" + str(fname_nb) + prefix[-4:]
        #    fname_nb += 1
        # DEBUG
        # print("PATH: %s" % out_fpath)

        os.rename(max_atom_fpath, atom_out_fpath)
        os.rename(max_residue_fpath, residue_out_fpath)
        for fn in os.listdir(outdir):
            if "_tmp_" in fn:
                os.remove(outdir + "/" + fn)

"""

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


        receptor_matcher = cup_match.Pdb_complex_to_unbound_partners_matcher(complex_pdb_file_path,
                                                                             unbound_receptor_pdb_path,
                                                                             bound_partner_r_chains,
                                                                             unbound_receptor_chains,
                                                                             out_dir)

        receptor_matcher.write_matchings_files()

        ligand_matcher = cup_match.Pdb_complex_to_unbound_partners_matcher(complex_pdb_file_path,
                                                                           unbound_ligand_pdb_path,
                                                                           bound_partner_l_chains,
                                                                           unbound_ligand_chains, 
                                                                           out_dir)
        ligand_matcher.write_matchings_files()

        """
        # get the atom matchings between bound and unbound form
        # receptor
        if len(bound_partner_r_chains) == len(unbound_partners_chains[0]):
            # easy case: only one chain in both bound and unbound files
            if len(bound_partner_r_chains) == 1:
                run_align(complex_pdb_id, unbound_partners_pdb_ids[0], 
                          bound_partner_r_chains[0], unbound_partners_chains[0][0], 
                          out_dir, "%s_" % unbound_partners_pdb_ids[0] )
            # medium case, several chains but same number in bound and unbound files
            else:
                run_combinations_align(complex_pdb_id, unbound_partners_pdb_ids[0], 
                                       bound_partner_r_chains, unbound_partners_chains[0], 
                                       out_dir, "%s_" % unbound_partners_pdb_ids[0])
        else:
            sys.exit("There should be as many receptor chains in the bound structure as the in the unbound one")
                    
        # ligand
        # easy case: only one chain in both bound and unbound files
        if len(bound_partner_l_chains) == len(unbound_partners_chains[1]) and \
           len(bound_partner_l_chains) == 1:
            run_align(complex_pdb_id, unbound_partners_pdb_ids[1], 
                      bound_partner_l_chains[0], unbound_partners_chains[1][0],
                      out_dir, "%s_" % unbound_partners_pdb_ids[1])
        # medium case, several chains but same number in bound and unbound files
        else:
            run_combinations_align(complex_pdb_id, unbound_partners_pdb_ids[1], 
                                   bound_partner_l_chains, unbound_partners_chains[1], 
                                   out_dir, "%s_"  % unbound_partners_pdb_ids[1])
        print("\n")
        """

    
    


