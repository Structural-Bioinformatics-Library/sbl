#!/usr/bin/python

from __future__ import division
import numpy as np
import molecular_data_structures as mds
import sys
import os

# Reads the information from the affinity_benchmark.tsv file. Namely,
# K_D, Delta_G and IRMSD for each entry
def fill_entry_infos(fpath, data):
    fh = open(fpath, "r")
    for line in fh:
        if "Binding Affinity Benchmark" in line:
            continue
        stuff = line.strip().split("\t")
        if "Complex PDB" in stuff[0]:
            continue
        pdb_id_and_chains = stuff[0].replace("\"", "").replace(":", "_")
        kd = float(stuff[7].replace("<", ""))
        delta_g = float(stuff[8])
        irmsd = float(stuff[9])
        data[pdb_id_and_chains] = (kd, delta_g, irmsd)
    fh.close()


#i################################################################################
# Fill containers

"""
header = "pdb_id " + \
         "chains " + \
         "kd " + \
         "delta_g " + \
         "prop_atoms_matched " + \
         "irmsd " + \
         "ivwipl " + \
         "s_diff_vol_so1 " + \
         "s_diff_vol_sogt1 " + \
         "s_diff_vol_not_int_surf " + \
         "s_diff_vol_not_int_bur " + \
         "nis_polar " + \
         "nis_charged " + \
         "nis_polar_diff " + \
         "nis_charged_diff " + \
         "nis_nb_polar " + \
         "nis_nb_charged " + \
         "nis_nb_polar_diff " + \
         "nis_nb_charged_diff " + \
         "solvation_eisen " + \
         "polar_surf_area" + \
         "\n"
"""

header = "pdb_id " + \
         "chains " + \
         "kd " + \
         "delta_g " + \
         "prop_atoms_matched " + \
         "irmsd " + \
         "ivwipl " + \
         "s_diff_vol_so1 " + \
         "s_diff_vol_sogt1 " + \
         "s_diff_vol_not_int_surf " + \
         "s_diff_vol_not_int_bur " + \
         "nis_polar " + \
         "nis_charged " + \
         "nis_polar_diff " + \
         "nis_charged_diff " + \
         "solvation_eisen " + \
         "polar_surf_area" + \
         "\n"

if len(sys.argv) != 2:
    sys.exit("Usage: %s path_to_/affinity_benchmark.tsv" % os.path.basename(sys.argv[0]))
    
sab_fpath = sys.argv[1]
output_fname = "data_vol.txt"

fh = open(output_fname, "w")
fh.write(header)
#
volume_variation_vs_rmsd_fh = open("median_volume_variation_vs_irmsd.txt", "w")
volume_variation_vs_rmsd_fh.write("irmsd all_ratio interface_ratio not_interface_ratio not_interface_buried_ratio\n")
#
volume_variation_all_fh = open("all_residue_volume_variations.txt", "w")
volume_variation_all_fh.write("bound unbound\n")
volume_variation_interface_fh = open("interface_residue_volume_variations.txt", "w")
volume_variation_interface_fh.write("bound unbound\n")
volume_variation_not_interface_fh = open("not_interface_residue_volume_variations.txt", "w")
volume_variation_not_interface_fh.write("bound unbound\n")
volume_variation_buried_not_interface_fh = open("buried_not_interface_residue_volume_variations.txt", "w")
volume_variation_buried_not_interface_fh.write("bound unbound\n")

bound_all_aa_volumes = dict()
bound_buried_aa_volumes = dict()
unbound_all_aa_volumes = dict()
unbound_buried_aa_volumes = dict()
for key in mds.Residue_data.all_residue_names:
    bound_all_aa_volumes[key] = []
    bound_buried_aa_volumes[key] = []
    unbound_all_aa_volumes[key] = []
    unbound_buried_aa_volumes[key] = []

# for res_dir in ["1KXQ_A_H"]:
for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir) or res_dir == "old" or \
       res_dir == "test":
        continue
    print(res_dir)

    bound_pdb_id = res_dir[0:4]
    bound_chains = res_dir[4:]
    #
    entry_infos = dict()
    fill_entry_infos(sab_fpath, entry_infos)

    cdc = mds.Complex_data_collector(res_dir)
    cdc.fetch_data()

    # Map the info found in affinity_benchmark.tsv to the previous
    # results. It is also a sanity check to see whether the chains
    # processed match those in the file
    sab_infos = ()
    if res_dir in entry_infos:
        sab_infos = entry_infos[res_dir]
    else:
        elts = res_dir.split("_")
        swapped_chains_res_dir = "%s_%s_%s" %(elts[0], elts[2], elts[1])
        if swapped_chains_res_dir in entry_infos:
            sab_infos = entry_infos[swapped_chains_res_dir]
        else:
            print("%s not found in infos" % res_dir)
            continue
    kd = sab_infos[0]
    delta_g = sab_infos[1]
    irmsd = sab_infos[2]


    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    # Compute properties
    
    EISEN_SOLVATION_THRESHOLD_FOR_POLAR = 0

    bound_nis_number = dict()
    unbound_nis_number = dict()
    #
    nb_matched_atoms = 0
    nb_unmatched_atoms = 0
    nb_matched_residues = 0
    nb_unmatched_residues = 0

    ipl = 0
    ivwipl = 0
    sum_atoms_at_interface_so_1_volume_differences = 0
    sum_atoms_at_interface_so_gt_1_volume_differences = 0
    sum_atoms_not_at_interface_buried_volume_differences = 0
    sum_atoms_not_at_interface_not_buried_volume_differences = 0

    bound_solvent_interaction = 0
    bound_polar_surface = 0

    nb_interface_atoms = 0

    all_residue_volumes = []
    interface_residue_volumes = []
    interface_residue_volumes = []
    not_interface_residue_volumes = []
    not_interface_buried_residue_volumes = []
    
    for chain_key in cdc.bound_file_data.chains:
        bound_chain = cdc.bound_file_data.chains[chain_key]
        if chain_key not in cdc.chain_matchings:
            residues = bound_chain.residues
            # print("Chain not found in matchings: %s %s" % chain_key)
            nb_unmatched_residues += len(residues)
            nb_unmatched_atoms += sum([len(residues[key].atoms) for key in residues])
            continue
        unbound_chain_key = cdc.chain_matchings[chain_key]
        unbound_pdb_id = unbound_chain_key[0]
        unbound_chain = cdc.unbound_files_data[unbound_pdb_id].chains[unbound_chain_key]
        
        for residue_key in bound_chain.residues:
            bound_residue = cdc.bound_file_data.chains[chain_key].residues[residue_key]
            if residue_key not in cdc.residue_matchings:
                # print("Residue not found in matchings: %s %s %s %s" % residue_key)
                nb_unmatched_residues += 1
                nb_unmatched_atoms += len(bound_residue.atoms)
                continue
            nb_matched_residues += 1
            unbound_residue_key = cdc.residue_matchings[residue_key]
            unbound_residue = unbound_chain.residues[unbound_residue_key]
            #
            bound_all_aa_volumes[bound_residue.residue_name].append(bound_residue.volume)
            unbound_all_aa_volumes[unbound_residue.residue_name].append(unbound_residue.volume)                
            if bound_residue.is_buried:
                bound_buried_aa_volumes[bound_residue.residue_name].append(bound_residue.volume)
            if unbound_residue.is_buried:
                unbound_buried_aa_volumes[unbound_residue.residue_name].append(unbound_residue.volume)
            #
            all_residue_volumes.append((bound_residue.volume, unbound_residue.volume))
            if not bound_residue.is_at_interface:
                not_interface_residue_volumes.append((bound_residue.volume, unbound_residue.volume))
                if bound_residue.is_buried and unbound_residue.is_buried:
                    not_interface_buried_residue_volumes.append((bound_residue.volume, unbound_residue.volume))
                #
                if not bound_residue.is_buried:
                    if bound_residue.residue_type not in bound_nis_number:
                        bound_nis_number[bound_residue.residue_type] = 0
                    bound_nis_number[bound_residue.residue_type] += 1                    
                #
                if not unbound_residue.is_buried:
                    if unbound_residue.residue_type not in unbound_nis_number:
                        unbound_nis_number[unbound_residue.residue_type] = 0
                    unbound_nis_number[unbound_residue.residue_type] += 1
            else:
                interface_residue_volumes.append((bound_residue.volume, unbound_residue.volume))
                
            
            for atom_key in bound_residue.atoms:
                bound_atom = cdc.bound_file_data.chains[chain_key].residues[residue_key].atoms[atom_key]
                if not atom_key in cdc.atom_matchings:
                    # print("Atom not found in matchings: %s %s" % atom_key)
                    nb_unmatched_atoms += 1
                    continue
                nb_matched_atoms += 1
                unbound_atom_key = cdc.atom_matchings[atom_key]
                unbound_atom = unbound_residue.atoms[unbound_atom_key]
                # DEBUG
                assert((bound_atom.is_at_interface == False and bound_atom.shelling_order is None) or \
                       (bound_atom.is_at_interface == True and bound_atom.shelling_order is not None))
                assert((unbound_atom.is_at_interface == False and unbound_atom.shelling_order is None) or \
                       (unbound_atom.is_at_interface == True and unbound_atom.shelling_order is not None))
                #
                volume_difference = bound_atom.volume - unbound_atom.volume
                bound_solvent_interaction += bound_atom.sasa * bound_atom.solvation
                if bound_atom.solvation < EISEN_SOLVATION_THRESHOLD_FOR_POLAR:
                    bound_polar_surface += bound_atom.sasa
                #
                if bound_atom.is_at_interface:
                    ivwipl += bound_atom.shelling_order / bound_atom.volume
                    ipl += bound_atom.shelling_order
                    nb_interface_atoms += 1
                    if bound_atom.shelling_order == 1:
                        sum_atoms_at_interface_so_1_volume_differences += volume_difference
                    else:
                        sum_atoms_at_interface_so_gt_1_volume_differences += volume_difference
                else:
                    if bound_atom.is_buried:
                            sum_atoms_not_at_interface_buried_volume_differences += volume_difference
                    else:
                            sum_atoms_not_at_interface_not_buried_volume_differences += volume_difference
                    

    nb_atoms = nb_unmatched_atoms + nb_matched_atoms
    nb_residues = nb_unmatched_residues + nb_matched_residues
    prop_atoms_matched = nb_matched_atoms / nb_atoms
  
    bound_nb_residues_not_at_interface_solvent_accessible = sum(bound_nis_number.values())
    unbound_nb_residues_not_at_interface_solvent_accessible = sum(unbound_nis_number.values())
    #
    bound_nis_polar_number = bound_nis_number["polar"]
    bound_nis_charged_number = bound_nis_number["charged"]
    unbound_nis_polar_number = unbound_nis_number["polar"]
    unbound_nis_charged_number = unbound_nis_number["charged"]
    #
    nis_polar_diff_number = bound_nis_polar_number - unbound_nis_polar_number
    nis_charged_diff_number = bound_nis_charged_number - unbound_nis_charged_number
    #
    bound_nis_polar_percent = bound_nis_number["polar"] / bound_nb_residues_not_at_interface_solvent_accessible
    bound_nis_charged_percent = bound_nis_number["charged"] / bound_nb_residues_not_at_interface_solvent_accessible
    unbound_nis_polar_percent = unbound_nis_number["polar"] / unbound_nb_residues_not_at_interface_solvent_accessible
    unbound_nis_charged_percent = unbound_nis_number["charged"] / unbound_nb_residues_not_at_interface_solvent_accessible
    #
    nis_polar_diff_percent = bound_nis_polar_percent - unbound_nis_polar_percent
    nis_charged_diff_percent = bound_nis_charged_percent - unbound_nis_charged_percent
  
    # print("interface_atoms: %s" % nb_interface_atoms)
    
    fh.write(" ".join(["%s"] * 17) %
             (
                 bound_pdb_id,
                 bound_chains,
                 kd,
                 delta_g,
                 prop_atoms_matched,
                 irmsd,
                 ivwipl,
                 sum_atoms_at_interface_so_1_volume_differences,
                 sum_atoms_at_interface_so_gt_1_volume_differences,
                 sum_atoms_not_at_interface_buried_volume_differences,
                 sum_atoms_not_at_interface_not_buried_volume_differences,
                 # bound_nis_polar_percent,
                 # bound_nis_charged_percent,
                 # nis_polar_diff_percent,
                 #  nis_charged_diff_percent,
                 bound_nis_polar_number,
                 bound_nis_charged_number,
                 nis_polar_diff_number,
                 nis_charged_diff_number,
                 bound_solvent_interaction,
                 bound_polar_surface
             )
             + "\n"
         )
    for elt in all_residue_volumes:
        volume_variation_all_fh.write("%s %s\n" % elt)
    for elt in interface_residue_volumes:
        volume_variation_interface_fh.write("%s %s\n" % elt)
    for elt in not_interface_residue_volumes:
        volume_variation_not_interface_fh.write("%s %s\n" % elt)
    for elt in not_interface_buried_residue_volumes:
        volume_variation_buried_not_interface_fh.write("%s %s\n" % elt)

    all_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in all_residue_volumes])
    interface_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in interface_residue_volumes])
    not_interface_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in not_interface_residue_volumes])
    not_interface_buried_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in not_interface_buried_residue_volumes])
    
    volume_variation_vs_rmsd_fh.write("%s %s %s %s %s %s\n" % (bound_pdb_id + bound_chains, irmsd, all_residue_median_volume_ratio, 
                                                               interface_residue_median_volume_ratio,
                                                               not_interface_residue_median_volume_ratio,
                                                               not_interface_buried_residue_median_volume_ratio))

for key in bound_all_aa_volumes:
    print("%s %s %s %s %s" % (key, 
                              np.median(bound_all_aa_volumes[key]),
                              np.median(bound_buried_aa_volumes[key]),
                              np.median(unbound_all_aa_volumes[key]),
                              np.median(unbound_buried_aa_volumes[key])))

fh.close()
volume_variation_all_fh.close()
volume_variation_not_interface_fh.close()
volume_variation_buried_not_interface_fh.close()
volume_variation_vs_rmsd_fh.close()

