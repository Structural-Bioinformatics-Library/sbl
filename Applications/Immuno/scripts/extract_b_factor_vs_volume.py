#! /usr/bin/python
from __future__ import division
import sys 
import os
import math
import glob
from PALSE import *
import numpy as np
import analysis_utils as utils


"""
After run_sbl_application_for_affinity.py has been run, collects
the B-factors and volume of every atoms
"""

SAS_EXPANSION_RADIUS = 1.4

#i################################################################################
# start functions

def get_packing(volume, radius):
    return volume / (4/3 * math.pi * (radius + SAS_EXPANSION_RADIUS) ** 3)

def fill_b_factor_vs_volume(bf_vol, res_dir):
    db = utils.prepare_PALSE_database(res_dir, "sbl-vorlume-pdb-whole-output__surface_volumes.xml") 
    items = db.get_all_elements_from_database("restrictions/item")[0]
    for item in items:
        bfact = float(item.find("particle/temperature_factor").text)
        volume = float(item.find("total_volume").text)
        radius = float(item.find("particle/radius").text)
        packing = get_packing(volume, radius)            
        bf_vol.append((bfact, volume, packing))

# end functions

b_factor_vs_volume = []

# over all complexes
for res_dir in sorted(os.listdir(".")):
    if not os.path.isdir(res_dir) or res_dir == "old" or \
       res_dir == "test":
        continue
    fill_b_factor_vs_volume(b_factor_vs_volume, res_dir)

with open("b_factor_vs_volume_packing.txt", "w") as bvfh:
    bvfh.write("b_factor volume packing\n")
    for elt in b_factor_vs_volume:
        bvfh.write("%s %s %s\n" % elt)
