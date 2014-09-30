#! /usr/bin/python
from __future__ import division
import sys 
import os
import math
import glob
from PALSE import *
import numpy as np


if len(sys.argv) < 2:
    sys.exit("Usage: %s id_cutoff (in [0,1])" % (sys.argv[0]))

SAS_EXPANSION_RADIUS = 1.4


###### start functions

def get_packing(volume, radius):
    return volume / (4/3 * math.pi * (radius + SAS_EXPANSION_RADIUS) ** 3)
    
def fill_matchings(matchings, directory, id_cutoff):
    # DEBUG
    # print(directory)
    for mfile in glob.glob("%s/*matchings*.txt" % directory):
        # DEBUG
        # print("%s  " % mfile)
        pdb_id = os.path.basename(mfile)[:4]
        # DEBUG
        # print(pdb_id)
        if pdb_id not in matchings:
            matchings[pdb_id] = {}
        with open(mfile) as fh:
            for line in fh:
                if "# Identity:" in line:
                    identity = float(line.split(" ")[2])
                    if identity < id_cutoff:
                        # DEBUG
                        # print("%s < %s" % (identity, id_cutoff))
                        return identity
                elif line[0] != "#" and line.strip() != "":
                    elt1, elt2 = map(int, line.split(" "))
                    matchings[pdb_id][elt2] = elt1

            #DEBUG
            # for key in matchings:
                # print("    %s" % len(matchings[key]))

    return identity

def fill_volumes_unbound(volumes, res_dir):
    # get directories only
    dirs = os.walk(res_dir).next()[1]
    for d in dirs:
        cur_dir = res_dir + "/" + d
        # DEBUG
        # print(cur_dir)
        pdb_id = d[0:4]
        volumes[pdb_id] = {}

        db_vorlume = PALSE_xml_DB()
        tmp = sys.stdout
        sys.stdout = open("/dev/null", "w")
        db_vorlume.load_from_directory(cur_dir, "sbl-vorlume-pdb-whole-output__surface_volumes.xml")
        sys.stdout.close()
        sys.stdout = tmp

        items = db_vorlume.get_all_elements_from_database("restrictions/item")[0]
        for item in items:
            volume = float(item.find("total_volume").text)
            radius = float(item.find("particle/radius").text)
            packing = get_packing(volume, radius)
            sernum = int(item.find("particle/atom_serial_number").text)
            volumes[pdb_id][sernum] = packing

def fill_so_and_packing_bound(packing, shelling, res_dir):
    db = PALSE_xml_DB()
    
     # temporary disabling of PALSE output on stdout
    tmp = sys.stdout
    sys.stdout = open("/dev/null", "w")
    db.load_from_directory(res_dir, "sbl-vorpack-pdb__packing.xml")
    sys.stdout.close()
    sys.stdout = tmp
 
    # NB: this gives the stats for the A side (Ig here), for the B side, query BA_packing
    particles_packing = db.get_all_elements_from_database("AB_packing/particle_packing")[0]
    particles_packing.extend(db.get_all_elements_from_database("BA_packing/particle_packing")[0])

    for part in particles_packing:
        shelling_order = int(part.find("shelling_order").text)
        volume_ratio = float(part.find("volume_ratio").text)
        sernum = int(part.find("particle/base/atom_serial_number").text)
        packing[sernum] = volume_ratio
        shelling[sernum] = shelling_order


####### end functions


out_fname = "data.txt"
discarded_fname = "discarded.txt"
out_fh = open(out_fname, "w")
disc_fh = open(discarded_fname, "w")

# out_fh.write("pdb_id ipl ipwso s_pack ipdwso iprwso opdwso oprwso s_diff_pack s_abs_diff_pack s_ratio_pack s_ratio_inv_pack s_diff_pack_so1 s_abs_diff_pack_so1 s_ratio_pack_so1 s_ratio_inv_pack_so1 s_diff_pack_sogt1 s_abs_diff_pack_sogt1 s_ratio_pack_sogt1 s_ratio_inv_pack_sogt1\n")
out_fh.write("pdb_id ipl ipwso s_pack ipdwso iprwso opdwso oprwso s_diff_pack p_ratio_pack s_diff_pack_so1 p_ratio_pack_so1 s_diff_pack_sogt1 p_ratio_pack_sogt1\n")

for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir) or res_dir == "old" or \
       res_dir == "test":
        continue

    # map from the atom serial numberin the independent structure
    # files to the same atom in the complex
    pdb_id = res_dir[:4]
    matchings = {}
    packing_all_unbound = {}
    packing_interface_bound = {}
    shelling_interface_bound = {}
    nb_interface_atoms = 0
    nb_interface_atoms_matched = 0
    cutoff = float(sys.argv[1])

    # print("#i################################################################################")
    seq_identity = fill_matchings(matchings, res_dir, cutoff)
    if seq_identity < cutoff:
        disc_fh.write("%s\n" % pdb_id)
        # print("%s\n" % pdb_id)
        continue
    fill_volumes_unbound(packing_all_unbound, res_dir)
    fill_so_and_packing_bound(packing_interface_bound, shelling_interface_bound, res_dir)

    ipl = 0
    ipwso = 0
    sum_packing = 0
    ipdwso = 0
    iprwso = 0
    opdwso = 0
    oprwso = 0
    sum_difference_packing_bu = 0
    #sum_abs_difference_packing_bu = 0
    prod_ratio_packing_bu = 1
    #sum_ratio_inv_packing_bu = 0
    sum_difference_packing_bu_so1 = 0
    #sum_abs_difference_packing_bu_so1 = 0
    prod_ratio_packing_bu_so1 = 0
    #sum_ratio_inv_packing_bu_so1 = 0
    sum_difference_packing_bu_sogt1 = 0    
    #sum_abs_difference_packing_bu_sogt1 = 0
    prod_ratio_packing_bu_sogt1 = 0
    #sum_ratio_inv_packing_bu_sogt1 = 0

    # DEBUG
    # print(matchings)
    #print(packing_interface_bound.keys())

    for key in packing_all_unbound:
        for u_ser_num in packing_all_unbound[key]:
            if not key in matchings:
                continue
            if not u_ser_num in matchings[key]:
                # print("Nope ", key, u_ser_num)
                continue
            b_ser_num = matchings[key][u_ser_num]
            if not b_ser_num in packing_interface_bound:
                # print("Nope2 ", key, b_ser_num)
                continue

            nb_interface_atoms_matched += 1
                
            # DEBUG
            #print("%s %s: %s %s " % (b_ser_num, u_ser_num, 
            #      packing_interface_bound[b_ser_num],
            #      packing_all_unbound[key][u_ser_num]))
            
            ipl += shelling_interface_bound[b_ser_num]
            ipwso += shelling_interface_bound[b_ser_num] / packing_interface_bound[b_ser_num]

            packing_unbound_diff = packing_interface_bound[b_ser_num] - packing_all_unbound[key][u_ser_num]
            #packing_unbound_diff_abs = abs(packing_interface_bound[b_ser_num] - packing_all_unbound[key][u_ser_num])
            packing_unbound_ratio = packing_interface_bound[b_ser_num] / packing_all_unbound[key][u_ser_num]
            #packing_unbound_ratio_inv = packing_all_unbound[key][u_ser_num] / packing_interface_bound[b_ser_num]

            # inverse-packing-difference-weighted SO
            ipdwso += shelling_interface_bound[b_ser_num] / packing_unbound_diff
            # inverse-packing-ratio-weighted SO
            iprwso += shelling_interface_bound[b_ser_num] / packing_unbound_ratio
            # opposite-packing-difference-weighted SO
            opdwso += shelling_interface_bound[b_ser_num] * (1 - packing_unbound_diff)
            # opposite-packing-ratio-weighted SO
            oprwso += shelling_interface_bound[b_ser_num] * (1 - packing_unbound_ratio)
            
            sum_packing += packing_interface_bound[b_ser_num]
            
            sum_difference_packing_bu += packing_unbound_diff
            #sum_abs_difference_packing_bu += packing_unbound_diff_abs
            prod_ratio_packing_bu *= packing_unbound_ratio
            #sum_ratio_inv_packing_bu += packing_unbound_ratio_inv

            if (shelling_interface_bound[b_ser_num] == 1):
                sum_difference_packing_bu_so1 += packing_unbound_diff
                #sum_abs_difference_packing_bu_so1 += packing_unbound_diff_abs
                prod_ratio_packing_bu_so1 += packing_unbound_ratio
                #sum_ratio_inv_packing_bu_so1 += packing_unbound_ratio_inv
            else:
                sum_difference_packing_bu_sogt1 += packing_unbound_diff
                #sum_abs_difference_packing_bu_sogt1 += packing_unbound_diff_abs
                prod_ratio_packing_bu_sogt1 += packing_unbound_ratio
                #sum_ratio_inv_packing_bu_sogt1 += packing_unbound_ratio_inv

    nb_interface_atoms = len(packing_interface_bound.keys())
    # DEBUG
    # print("ratio atoms at interface: %s" % nb_interface_atoms_matched / nb_interface_atoms)
    ratio_matched = nb_interface_atoms_matched / nb_interface_atoms
    
    # print which stat would cause the current complex to be discarded
    # given the proper threshold
    """
    if (seq_identity < ratio_matched):
        print("%s %s" % (pdb_id, seq_identity))
    else:
        print("%s %s" % (pdb_id, ratio_matched))
    """

    if (ratio_matched) >= cutoff:
        #out_fh.write("%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s\n" % 
        out_fh.write("%s %s %s %s %s %s %s %s %s %s %s %s %s %s\n" % 
              (pdb_id, 
               ipl, 
               ipwso,
               sum_packing, 
               ipdwso, 
               iprwso, 
               opdwso, 
               oprwso,
               sum_difference_packing_bu, 
               #sum_abs_difference_packing_bu, 
               prod_ratio_packing_bu,
               #sum_ratio_inv_packing_bu,
               sum_difference_packing_bu_so1,
               #sum_abs_difference_packing_bu_so1,
               prod_ratio_packing_bu_so1,
               #sum_ratio_inv_packing_bu_so1,
               sum_difference_packing_bu_sogt1, 
               #sum_abs_difference_packing_bu_sogt1, 
               prod_ratio_packing_bu_sogt1,
               #sum_ratio_inv_packing_bu_sogt1
               ))
    else:
        disc_fh.write("%s\n" % pdb_id)
        # print("%s\n" % pdb_id)

out_fh.close()
disc_fh.close()
