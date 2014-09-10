#! /usr/bin/python
import sys 
import os
from PALSE import *
import numpy as np

infos = {}
shelling_times_packing = []

print("pdb_id ipl packing-weighted_SO opposite_packing-weighted_SO inverse_packing-weighted_SO")
for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir):
        continue
    infos[res_dir] = [0, 0, 0, 0]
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
        shelling_times_packing.append(shelling_order * volume_ratio)
        # ipl
        infos[res_dir][0] += shelling_order
        # SO weigthed by packing 
        infos[res_dir][1] += volume_ratio * shelling_order
        # SO weigthed by opposite packing 
        infos[res_dir][2] += (1 - volume_ratio) * shelling_order
        # SO weigthed by inverse packing 
        infos[res_dir][3] += (1 / volume_ratio) * shelling_order

    print("%s %s %s %s %s" % (res_dir, infos[res_dir][0], infos[res_dir][1], 
                              infos[res_dir][2], infos[res_dir][3]))
