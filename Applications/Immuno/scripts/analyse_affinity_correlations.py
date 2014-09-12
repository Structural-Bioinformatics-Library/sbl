#! /usr/bin/python
from __future__ import division
import sys 
import os
import math
from PALSE import *
import numpy as np

# values in {"first partner", "second partner", "both overall", "both averaged"}
computation_mode = "both overall"

infos = {}
# split by partner
infos_p1 = {}
infos_p2 = {}



def mean(a, b):
    return (a + b) / 2


#print("pdb_id ipl packing-weighted_SO opposite_packing-weighted_SO inverse_packing-weighted_SO")
print("pdb_id ipwso sq_ipwso ipwso_sq sqrt_ipwso ipwso_sqrt")
for res_dir in sorted(os.listdir(".")):
    
    sq_ipwso = 0
    ipwso_sq = 0
    sqrt_ipwso = 0
    ipwso_sqrt = 0 

    if not os.path.isdir(res_dir):
        continue
    infos[res_dir] = [0, 0, 0, 0]
    infos_p1[res_dir] = [0, 0, 0, 0]
    infos_p2[res_dir] = [0, 0, 0, 0]
    db = PALSE_xml_DB()
     # temporary disabling of PALSE output on stdout
    tmp = sys.stdout
    sys.stdout = open("/dev/null", "w")
    db.load_from_directory(res_dir, "sbl-vorpack-pdb__packing.xml")
    sys.stdout.close()
    sys.stdout = tmp
    # NB: this gives the stats for the A side (Ig here), for the B side, query BA_packing
    particles_packing_p1 = db.get_all_elements_from_database("AB_packing/particle_packing")[0]
    particles_packing_p2 = db.get_all_elements_from_database("BA_packing/particle_packing")[0]
    for part in particles_packing_p1:
        shelling_order = int(part.find("shelling_order").text)
        volume_ratio = float(part.find("volume_ratio").text)
        # ipl
        infos[res_dir][0] += shelling_order
        infos_p1[res_dir][0] += shelling_order
        # SO weigthed by packing 
        infos[res_dir][1] += volume_ratio * shelling_order
        infos_p1[res_dir][1] += volume_ratio * shelling_order
        # SO weigthed by opposite packing 
        infos[res_dir][2] += (1 - volume_ratio) * shelling_order
        infos_p1[res_dir][2] += (1 - volume_ratio) * shelling_order
        # SO weigthed by inverse packing 
        infos[res_dir][3] += (1 / volume_ratio) * shelling_order
        infos_p1[res_dir][3] += (1 / volume_ratio) * shelling_order

        ### experiemental
        sq_ipwso += shelling_order * (1 / volume_ratio)**2
        ipwso_sq += shelling_order * (1 / volume_ratio)
        sqrt_ipwso += shelling_order * math.sqrt((1 / volume_ratio))
        ipwso_sqrt += shelling_order * (1 / volume_ratio)

    for part in particles_packing_p2:
        shelling_order = int(part.find("shelling_order").text)
        volume_ratio = float(part.find("volume_ratio").text)
        # ipl
        infos[res_dir][0] += shelling_order
        infos_p2[res_dir][0] += shelling_order
        # SO weigthed by packing 
        infos[res_dir][1] += volume_ratio * shelling_order
        infos_p2[res_dir][1] += volume_ratio * shelling_order
        # SO weigthed by opposite packing 
        infos[res_dir][2] += (1 - volume_ratio) * shelling_order
        infos_p2[res_dir][2] += (1 - volume_ratio) * shelling_order
        # SO weigthed by inverse packing 
        infos[res_dir][3] += (1 / volume_ratio) * shelling_order
        infos_p2[res_dir][3] += (1 / volume_ratio) * shelling_order

        ### experimental
        sq_ipwso += shelling_order * (1 / volume_ratio)**2
        ipwso_sq += shelling_order * (1 / volume_ratio)
        sqrt_ipwso += shelling_order * math.sqrt((1 / volume_ratio))
        ipwso_sqrt += shelling_order * (1 / volume_ratio)

        
    # experimental
    print("%s %s %s %s %s %s" % (res_dir, infos[res_dir][3], sq_ipwso, 
                              ipwso_sq**2, sqrt_ipwso, math.sqrt(ipwso_sqrt)))
    continue
    # end experimental
        
    # all particles are in the same bag
    if  computation_mode == "first partner":
        print("%s %s %s %s %s" % (res_dir, infos_p1[res_dir][0], infos_p1[res_dir][1], 
                                  infos_p1[res_dir][2], infos_p1[res_dir][3]))
    elif computation_mode == "second partner":
        print("%s %s %s %s %s" % (res_dir, infos_p2[res_dir][0], infos_p2[res_dir][1], 
                                  infos_p2[res_dir][2], infos_p2[res_dir][3]))
    elif computation_mode == "both overall":
        print("%s %s %s %s %s" % (res_dir, infos[res_dir][0], infos[res_dir][1], 
                                  infos[res_dir][2], infos[res_dir][3]))
    elif computation_mode == "both averaged":
        print("%s %s %s %s %s" % (res_dir, 
                                  mean(infos_p1[res_dir][0], infos_p2[res_dir][0]), 
                                  mean(infos_p1[res_dir][1], infos_p2[res_dir][1]), 
                                  mean(infos_p1[res_dir][2], infos_p2[res_dir][2]), 
                                  mean(infos_p1[res_dir][3], infos_p2[res_dir][3])))
    else:
        sys.exit("Bad developper inside")
