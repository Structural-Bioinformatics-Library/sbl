#!/usr/bin/python

from __future__ import division
import numpy as np
import complex_analysis_molecular_data_structures as camds
import sys
import os


#i################################################################################
## functions

## Reads the information from the affinity_benchmark.tsv file. Namely,
## K_D, Delta_G and IRMSD for each entry
def fill_entry_infos(p_fpath, p_data):
    m_fh = open(p_fpath, "r")
    for m_line in m_fh:
        if "Binding Affinity Benchmark" in m_line:
            continue
        m_stuff = m_line.strip().split("\t")
        if "Complex PDB" in m_stuff[0]:
            continue
        # remove quotes and replace colons by underscores to get
        # <PDB_ID>_<RECEPTOR_CHAIN>_<LIGAND_CHAIN>
        m_pdb_id_and_chains = m_stuff[0].replace("\"", "").replace(":", "_")
        # some values are only known approximately, remove the "<"
        # sign for them
        m_kd = float(m_stuff[7].replace("<", ""))
        m_delta_g = float(m_stuff[8])
        m_irmsd = float(m_stuff[9])
        p_data[m_pdb_id_and_chains] = (m_kd, m_delta_g, m_irmsd)
    m_fh.close()

## Map the info found in affinity_benchmark.tsv to the computed
## results. It is also a sanity check to see whether the chains
## processed match those in the file
def get_entry_info_from_sab_file(p_res_dir, p_entry_infos):
    m_sab_infos = ()
    # the directory name should be like
    # <PDB_ID>_<RECEPTOR_CHAIN>_<LIGAND_CHAIN>. If no entry in
    # p_entry_infos matches this identifier, it could be that
    # <RECEPTOR_CHAIN> and <LIGAND_CHAIN> have been exchanged so we
    # try to swap them. If it fails we exit.
    if p_res_dir in p_entry_infos:
        m_sab_infos = p_entry_infos[p_res_dir]
    else:
        m_elts = p_res_dir.split("_")
        m_swapped_chains_res_dir = "%s_%s_%s" %(m_elts[0], m_elts[2], m_elts[1])
        if m_swapped_chains_res_dir in p_entry_infos:
            m_sab_infos = p_entry_infos[m_swapped_chains_res_dir]
        else:
            sys.exit("%s not found in infos\n" % p_res_dir)
    #
    m_kd = m_sab_infos[0]
    m_delta_g = m_sab_infos[1]
    m_irmsd = m_sab_infos[2]
    return (m_kd, m_delta_g, m_irmsd)

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# helpers to update the various computed parameters

## Count the number of non-buried residues at interface by type.
def update_nis_number(p_nis_container, p_residue):
    # DEBUG
    assert(p_residue.residue_type is not None)
    assert(p_residue.is_at_interface is not None)
    assert(p_residue.is_buried is not None)
    #
    m_residue_type = p_residue.residue_type
    if not p_residue.is_at_interface and not p_residue.is_buried:
        if m_residue_type not in p_nis_container:
            p_nis_container[m_residue_type] = 0
        p_nis_container[m_residue_type] += 1

## Compute the shelling order divided by atom volume for an interface
## atom possibly limited to particular shelling orders
def update_ivwipl(p_atom, lower_so=None, upper_so=None):
    # DEBUG
    assert(p_atom.is_at_interface is not None)
    assert(p_atom.volume is not None)
    assert(p_atom.volume != 0)
    #
    if p_atom.is_at_interface:
        # DEBUG
        assert(p_atom.shelling_order is not None)
        #
        if (lower_so is None or p_atom.shelling_order >= lower_so) and \
           (upper_so is None or p_atom.shelling_order <= upper_so):
            return p_atom.shelling_order / p_atom.volume
        else:
            return 0
    else:
        return 0

## Get the surface contributed by an atom of a certain polarity
def update_polar_surface(p_atom, p_threshold):
    # DEBUG
    assert(p_atom.solvation is not None)
    assert(p_atom.sasa is not None)
    #
    if p_atom.solvation < p_threshold:
        return p_atom.sasa
    else:
        return 0

## Store the volume of a residue depending on its buried/surface state
def update_aa_volumes(p_residue, p_buried_container, p_surface_container):
    # DEBUG
    assert(p_residue.is_buried is not None)
    assert(p_residue.volume is not None)
    assert(p_residue.volume != 0)
    assert(p_residue.residue_name is not None)
    #
    if p_residue.is_buried:
        p_buried_container[p_residue.residue_name].append(p_residue.volume)
    else:
        p_surface_container[p_residue.residue_name].append(p_residue.volume)

## Store the volume of a residue depending on its buried/surface state
## and interface stsate, for both the bound and unbound structures.
def update_residue_volumes(p_bound_residue, p_unbound_residue, p_interface_container,
                           p_buried_container, p_surface_container, p_changed_container):
    # DEBUG
    assert(p_bound_residue.is_at_interface is not None)
    assert(p_bound_residue.is_buried is not None)
    assert(p_unbound_residue.is_buried is not None)
    assert(p_bound_residue.volume is not None)
    assert(p_bound_residue.volume != 0)
    assert(p_unbound_residue.volume is not None)
    assert(p_unbound_residue.volume != 0)
    #
    if p_bound_residue.is_at_interface:
        p_interface_container.append((p_bound_residue.volume, p_unbound_residue.volume))
    else:
        if p_bound_residue.is_buried and p_unbound_residue.is_buried:
            p_buried_container.append((p_bound_residue.volume, p_unbound_residue.volume))
        #
        elif (not p_bound_residue.is_buried) and (not p_unbound_residue.is_buried):
            p_surface_container.append((p_bound_residue.volume, p_unbound_residue.volume))
        else:
            p_changed_container.append((p_bound_residue.volume, p_unbound_residue.volume))

## Check that a residue is at the surface
def update_surface_residues(p_residue):
    # DEBUG
    assert(p_residue.is_buried is not None)
    assert(p_residue.is_at_interface is not None)
    #
    if (not p_residue.is_buried) and (not p_residue.is_at_interface):
        return 1
    else:
        return 0

# # a contact consist of two atoms or an atom and a water molecule
# def update_irc_numbers(p_irc_container, p_contact):
#     # DEBUG
#     assert(p_residue.residue_type is not None)
#     assert(p_residue.is_at_interface is not None)
#     assert(p_residue.is_buried is not None)
#     #
#     m_residue_type = p_residue.residue_type
#     if not p_residue.is_at_interface and not p_residue.is_buried:
#         if m_residue_type not in p_ire_container:
#             p_irc_container[m_residue_type] = 0
#         p_irc_container[m_residue_type] += 1


#i################################################################################
# globals delcaration and initialization, output file handling 

HEADER_LIST = ["pdb_id"]
HEADER_LIST.append("chains")
HEADER_LIST.append("kd")
HEADER_LIST.append("delta_g")
HEADER_LIST.append("prop_atoms_matched")
HEADER_LIST.append("irmsd")
HEADER_LIST.append("ivwipl")
# HEADER_LIST.append("ivwipl_so1")
# HEADER_LIST.append("ivwipl_sogt1")
HEADER_LIST.append("s_diff_vol_so1")
HEADER_LIST.append("s_diff_vol_sogt1")
HEADER_LIST.append("s_diff_vol_not_int_bur")
HEADER_LIST.append("s_diff_vol_not_int_surf")
HEADER_LIST.append("nis_polar")
HEADER_LIST.append("nis_charged")
HEADER_LIST.append("nis_polar_diff")
HEADER_LIST.append("nis_charged_diff")
HEADER_LIST.append("solvation_eisen")
HEADER_LIST.append("polar_surf_area")
HEADER_LIST.append("\n")
HEADER = " ".join(HEADER_LIST)

HEADER_BONVIN = "pdb_id chains irmsd kd delta_g nb_interface_atoms nis_polar nis_charged\n"
EISEN_SOLVATION_THRESHOLD_FOR_POLAR = 0

if len(sys.argv) != 2:
    sys.exit("Usage: %s path_to/affinity_benchmark.tsv" % os.path.basename(sys.argv[0]))

sab_fpath = sys.argv[1]
OUTPUT_FNAME = "data_vol.txt"
fh = open(OUTPUT_FNAME, "w")
fh.write(HEADER)
#
BONVIN_FNAME = "data_bonvin.txt"
bv_fh = open(BONVIN_FNAME, "w")
bv_fh.write(HEADER_BONVIN)
#
volume_variation_vs_rmsd_fh = open("median_volume_variation_vs_irmsd.txt", "w")
volume_variation_vs_rmsd_fh.write("irmsd interface_ratio buried_ratio surface_ratio changed_ratio\n")
#
volume_variation_interface_fh = open("interface_residue_volume_variations.txt", "w")
volume_variation_interface_fh.write("bound unbound\n")
volume_variation_buried_fh = open("buried_residue_volume_variations.txt", "w")
volume_variation_buried_fh.write("bound unbound\n")
volume_variation_surface_fh = open("surface_residue_volume_variations.txt", "w")
volume_variation_surface_fh.write("bound unbound\n")
volume_variation_changed_fh = open("changed_residue_volume_variations.txt", "w")
volume_variation_changed_fh.write("bound unbound\n")
#
interface_volumes_fh = open("interface_volumes_by_complex.txt", "w")

# get the information from the SAB file
entry_infos = dict()
fill_entry_infos(sab_fpath, entry_infos)

bound_buried_aa_volumes = dict()
bound_surface_aa_volumes = dict()
unbound_buried_aa_volumes = dict()
unbound_surface_aa_volumes = dict()
for key in camds.Residue_data.all_residue_names:
    bound_buried_aa_volumes[key] = []
    bound_surface_aa_volumes[key] = []
    unbound_buried_aa_volumes[key] = []
    unbound_surface_aa_volumes[key] = []

#i################################################################################
# Data extraction and parameters computations

# for res_dir in ["1JWH_CD_A"]:
for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir) or res_dir == "old" or \
       res_dir == "test":
        continue
    print(res_dir)

    bound_pdb_id = res_dir[0:4]
    bound_chain_ids = res_dir[5:]
    cdc = camds.Complex_data_collector(res_dir)
    cdc.fetch_data()
    kd, delta_g, irmsd = get_entry_info_from_sab_file(res_dir, entry_infos)


    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    # no matching needed: ivwipl, nis, solvation, polar-surf, nb_interface_atoms
    
    nis_bound_no_matchings = dict()
    ivwipl = 0
    # ivwipl_so1 = 0
    # ivwipl_sogt1 = 0
    bound_solvent_interaction = 0
    bound_polar_surface = 0
    nb_interface_atoms = 0
    nb_atoms = 0
    nb_bound_surface_residues = 0    
    interface_volumes = []


    for chain_key in cdc.bound_file_data.chains:
        bound_chain = cdc.bound_file_data.chains[chain_key]
        #
        for residue_key in bound_chain.residues:
            bound_residue = cdc.bound_file_data.chains[chain_key].residues[residue_key]
            # DEBUG
            assert((bound_residue.sasa == 0 and bound_residue.is_buried == True) or \
                   (bound_residue.sasa != 0 and bound_residue.is_buried == False))
            #
            update_nis_number(nis_bound_no_matchings, bound_residue)
            nb_bound_surface_residues += update_surface_residues(bound_residue)
            #
            for atom_key in bound_residue.atoms:
                bound_atom = cdc.bound_file_data.chains[chain_key].residues[residue_key].atoms[atom_key]
                # DEBUG
                assert((bound_atom.is_at_interface == False and bound_atom.shelling_order is None) or \
                       (bound_atom.is_at_interface == True and bound_atom.shelling_order is not None))
                assert((bound_atom.sasa == 0 and bound_atom.is_buried == True) or \
                       (bound_atom.sasa != 0 and bound_atom.is_buried == False))
                #
                # DEBUG
                assert(bound_atom.is_at_interface is not None)
                #
                nb_atoms += 1
                nb_interface_atoms += (1 if bound_atom.is_at_interface else 0)
                #
                ivwipl += update_ivwipl(bound_atom)
                # ivwipl_so1 += update_ivwipl(bound_atom, lower_so=1, upper_so=1)
                # ivwipl_sogt1 += update_ivwipl(bound_atom, lower_so=2)
                #
                bound_solvent_interaction += bound_atom.sasa * bound_atom.solvation
                bound_polar_surface += update_polar_surface(bound_atom, EISEN_SOLVATION_THRESHOLD_FOR_POLAR)

    bound_nis_polar_nb = nis_bound_no_matchings["polar"]
    bound_nis_charged_nb = nis_bound_no_matchings["charged"]
    bound_nis_polar_percent = nis_bound_no_matchings["polar"] / nb_bound_surface_residues
    bound_nis_charged_percent = nis_bound_no_matchings["charged"] / nb_bound_surface_residues


    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    # matching necessary: prop_atoms_matched, s_diff_vol, nis_diff, residue volume variations
    
    nb_atoms_matched = 0
    #
    nb_interface_atoms_matched = 0
    prop_interface_atom_matched = 0
    #
    sum_atoms_at_interface_so_1_volume_differences = 0
    sum_atoms_at_interface_so_gt_1_volume_differences = 0
    sum_atoms_not_at_interface_buried_volume_differences = 0
    sum_atoms_not_at_interface_not_buried_volume_differences = 0
    #
    nis_bound_nb = dict()
    nis_unbound_nb = dict()
    #
    interface_residue_volumes = []
    surface_residue_volumes = []
    buried_residue_volumes = []
    # if the status buried/surface has changed upon complex formation
    changed_residue_volumes = []

    for chain_key in cdc.bound_file_data.chains:
        bound_chain = cdc.bound_file_data.chains[chain_key]
        # DEBUG
        assert(chain_key in cdc.chain_matchings)
        #
        unbound_chain_key = cdc.chain_matchings[chain_key]
        unbound_pdb_id = unbound_chain_key[0]
        unbound_chain = cdc.unbound_files_data[unbound_pdb_id].chains[unbound_chain_key]
        #
        for residue_key in bound_chain.residues:
            bound_residue = cdc.bound_file_data.chains[chain_key].residues[residue_key]
            # DEBUG
            assert((bound_residue.sasa == 0 and bound_residue.is_buried == True) or \
                   (bound_residue.sasa != 0 and bound_residue.is_buried == False))
            #
            if residue_key not in cdc.residue_matchings:
                # print("Residue not found in matchings: %s %s %s %s" % residue_key)
                continue
            unbound_residue_key = cdc.residue_matchings[residue_key]
            unbound_residue = unbound_chain.residues[unbound_residue_key]
            # DEBUG
            assert((unbound_residue.sasa == 0 and unbound_residue.is_buried == True) or \
                   (unbound_residue.sasa != 0 and unbound_residue.is_buried == False))
            #
            update_aa_volumes(bound_residue, bound_buried_aa_volumes, bound_surface_aa_volumes)
            update_aa_volumes(unbound_residue, unbound_buried_aa_volumes, unbound_surface_aa_volumes)
            #
            update_residue_volumes(bound_residue, unbound_residue, interface_residue_volumes,
                                   buried_residue_volumes,
                                   surface_residue_volumes,
                                   changed_residue_volumes)
            #
            update_nis_number(nis_bound_nb, bound_residue)
            update_nis_number(nis_unbound_nb, unbound_residue)
            #
            for atom_key in bound_residue.atoms:
                bound_atom = cdc.bound_file_data.chains[chain_key].residues[residue_key].atoms[atom_key]
                # DEBUG
                assert((bound_atom.is_at_interface == False and bound_atom.shelling_order is None) or \
                       (bound_atom.is_at_interface == True and bound_atom.shelling_order is not None))
                assert((bound_atom.sasa == 0 and bound_atom.is_buried == True) or \
                       (bound_atom.sasa != 0 and bound_atom.is_buried == False))
                #
                if not atom_key in cdc.atom_matchings:
                    # print("Atom not found in matchings: %s %s" % atom_key)
                    continue
                nb_atoms_matched += 1
                if bound_residue.atoms[atom_key].is_at_interface:
                    nb_interface_atoms_matched += 1
                #
                unbound_atom_key = cdc.atom_matchings[atom_key]
                unbound_atom = unbound_residue.atoms[unbound_atom_key]
                # DEBUG
                assert((unbound_atom.is_at_interface == False and unbound_atom.shelling_order is None) or \
                       (unbound_atom.is_at_interface == True and unbound_atom.shelling_order is not None))
                assert((unbound_atom.sasa == 0 and unbound_atom.is_buried == True) or \
                       (unbound_atom.sasa != 0 and unbound_atom.is_buried == False))
                #
                # DEBUG
                assert(bound_atom.volume is not None)
                assert(bound_atom.volume != 0)
                assert(unbound_atom.volume is not None)
                assert(unbound_atom.volume != 0)
                #
                volume_difference = bound_atom.volume - unbound_atom.volume
                if bound_atom.is_at_interface:
                    interface_volumes.append(bound_atom.volume)
                    # DEBUG
                    assert(bound_atom.shelling_order is not None)
                    #
                    if bound_atom.shelling_order == 1:
                        sum_atoms_at_interface_so_1_volume_differences += volume_difference
                    else:
                        sum_atoms_at_interface_so_gt_1_volume_differences += volume_difference
                else:
                    # DEBUG
                    assert(bound_atom.is_buried is not None)
                    #
                    if bound_atom.is_buried:
                        sum_atoms_not_at_interface_buried_volume_differences += volume_difference
                    else:
                        sum_atoms_not_at_interface_not_buried_volume_differences += volume_difference

    prop_atoms_matched = nb_atoms_matched / nb_atoms
    prop_atoms_matched_at_interface = nb_interface_atoms_matched / nb_interface_atoms

    nis_polar_diff_nb = nis_bound_nb["polar"] - nis_unbound_nb["polar"]
    nis_charged_diff_nb = nis_bound_nb["charged"] - nis_unbound_nb["charged"]
    #
    bound_nb_residues_surface = sum(nis_bound_nb.values())
    unbound_nb_residues_surface = sum(nis_unbound_nb.values())
    #
    nis_polar_diff_percent = nis_bound_nb["polar"] / bound_nb_residues_surface - \
                             nis_unbound_nb["polar"] / unbound_nb_residues_surface
    nis_charged_diff_percent = nis_bound_nb["charged"] / bound_nb_residues_surface - \
                               nis_unbound_nb["charged"] / unbound_nb_residues_surface



    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    
    # TODO next:    
    # vorlume without water for BSA per residue type
    
    # cdc_ics = camds.Complex_data_collector(res_dir, vlfn=sbl-vorlume__water__surface_volumes.xml)
    # cdc_ics.fetch_data()

    # get atomic contacts from intervor data
    # for each contact (a, b)
    #   get the parent residue of a and b
    #   get the type of the parent residue of a and b
    # the type of contact is sorted(type(residue(a)), type(residue(b)))
    # compute the BSA of both atoms
    # add the BSA to the type-specific BSA contact count

    #  PB: if an atom makes everal contacts, its BSA will be counted several times
    #  -> back up to counts for the time being

    
    

    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    # output

    bv_fh.write("%s %s %s %s %s %s %s %s\n" %
                (
                    bound_pdb_id,
                    bound_chain_ids,
                    irmsd, kd,
                    delta_g,
                    nb_interface_atoms, 
                    bound_nis_polar_percent,
                    bound_nis_charged_percent))
    
    fh.write(" ".join(["%s"] * 17) %
             (
                 bound_pdb_id,
                 bound_chain_ids,
                 kd,
                 delta_g,
                 prop_atoms_matched,
                 irmsd,
                 ivwipl,
                 # ivwipl_so1,
                 # ivwipl_sogt1,
                 sum_atoms_at_interface_so_1_volume_differences,
                 sum_atoms_at_interface_so_gt_1_volume_differences,
                 sum_atoms_not_at_interface_buried_volume_differences,
                 sum_atoms_not_at_interface_not_buried_volume_differences,
                 bound_nis_polar_percent,
                 bound_nis_charged_percent,
                 nis_polar_diff_percent,
                 nis_charged_diff_percent,
                 # bound_nis_polar_nb,
                 # bound_nis_charged_nb,
                 # nis_polar_diff_nb,
                 # nis_charged_diff_nb,
                 bound_solvent_interaction,
                 bound_polar_surface
             )
             + "\n"
         )
    for elt in interface_residue_volumes:
        volume_variation_interface_fh.write("%s %s\n" % elt)
    for elt in buried_residue_volumes:
        volume_variation_buried_fh.write("%s %s\n" % elt)
    for elt in surface_residue_volumes:
        volume_variation_surface_fh.write("%s %s\n" % elt)
    for elt in changed_residue_volumes:
        volume_variation_changed_fh.write("%s %s\n" % elt)

    interface_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in interface_residue_volumes])
    buried_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in buried_residue_volumes])
    surface_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in surface_residue_volumes])
    changed_residue_median_volume_ratio = np.median([(x[0] / x[1]) for x in changed_residue_volumes])

    volume_variation_vs_rmsd_fh.write("%s %s %s %s %s %s\n" % (bound_pdb_id + "_" + bound_chain_ids, irmsd,
                                                               interface_residue_median_volume_ratio,
                                                               buried_residue_median_volume_ratio,
                                                               surface_residue_median_volume_ratio,
                                                               changed_residue_median_volume_ratio))

    interface_volumes_fh.write(bound_pdb_id + " ")
    interface_volumes_fh.write(" ".join(map(str, interface_volumes)) + "\n")

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# some extra stats: median residue volumes

for key in bound_buried_aa_volumes:
    print("%s %s %s %s %s" % (key,
                              np.median(bound_surface_aa_volumes[key]),
                              np.median(bound_buried_aa_volumes[key]),
                              np.median(unbound_surface_aa_volumes[key]),
                              np.median(unbound_buried_aa_volumes[key])))


fh.close()
bv_fh.close()
volume_variation_interface_fh.close()
volume_variation_buried_fh.close()
volume_variation_surface_fh.close()
volume_variation_changed_fh.close()
volume_variation_vs_rmsd_fh.close()
interface_volumes_fh.close()
