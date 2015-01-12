#! /usr/bin/python
from __future__ import division
import os
from PALSE import *
import analysis_utils as utils

# Reads the output of vorpack to get the list interface atoms in the
# bound complex along with their packing and shelling order.  The data
# structures are dictionaries indexed by the serial number of the
# bound partners which maps packing/shelling order/volume of the
# corresponding atom
def fetch_vorpack_data_bound(packing, shelling, volumes, res_dir):
    db = utils.prepare_PALSE_database(res_dir, "sbl-vorpack-ABW_A_AB__packing.xml")
    particles_packing = db.get_all_elements_from_database("packing/particle_packing")[0]
    db = utils.prepare_PALSE_database(res_dir, "sbl-vorpack-ABW_B_BA__packing.xml")
    particles_packing.extend(db.get_all_elements_from_database("packing/particle_packing")[0])
    for part in particles_packing:
        shelling_order = int(part.find("shelling_order").text)
        volume_ratio = float(part.find("volume_ratio").text)
        volume = float(part.find("volume").text)
        sernum = int(part.find("particle/atom_serial_number").text)
        packing[sernum] = volume_ratio
        shelling[sernum] = shelling_order
        volumes[sernum] = volume


# results for all entries
for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir) or res_dir == "old" or \
       res_dir == "test":
        continue

    packing_interface_bound = {}
    shelling_interface_bound = {}
    volume_interface_bound = {} 
    fetch_vorpack_data_bound(packing_interface_bound,
                             shelling_interface_bound,
                             volume_interface_bound,
                             res_dir)
        

    # special output to study the volume distribution of the interface
    # at the atomic level
    print("PDB_%s <- c(%s)" % (res_dir, ", ".join(map(str, volume_interface_bound.values()))))
