#!/usr/bin/env python3

import re  #regular expressions 
import sys #misc system
import os
import pdb
import numpy
from SBL import PALSE
from PALSE import *

filepath = sys.argv[1]
directory, filename = os.path.split(filepath)

database = PALSE_xml_DB()
database.load_from_directory(directory, filename)

bond_elements = database.get_all_elements_from_database("HarmonicBondForce/Bond")[0]
bonds = []
for i in range(len(bond_elements)):
    bonds.append((float(bond_elements[i].attrib["length"]), float(bond_elements[i].attrib["k"])))

angle_elements = database.get_all_elements_from_database("HarmonicAngleForce/Angle")[0]
angles = []
for i in range(len(angle_elements)):
    angles.append((float(angle_elements[i].attrib["angle"]), float(angle_elements[i].attrib["k"])))

proper_elements = database.get_all_elements_from_database("PeriodicTorsionForce/Proper")[0]
propers = []
for i in range(len(proper_elements)):
    propers.append((float(proper_elements[i].attrib["periodicity1"]), float(proper_elements[i].attrib["phase1"]), float(proper_elements[i].attrib["k1"])))
    if "k2" in proper_elements[i].attrib:
        propers.append((float(proper_elements[i].attrib["periodicity2"]), float(proper_elements[i].attrib["phase2"]), float(proper_elements[i].attrib["k2"])))
        
    if "k3" in proper_elements[i].attrib:
        propers.append((float(proper_elements[i].attrib["periodicity3"]), float(proper_elements[i].attrib["phase3"]), float(proper_elements[i].attrib["k3"])))
          
    if "k4" in proper_elements[i].attrib:
        propers.append((float(proper_elements[i].attrib["periodicity4"]), float(proper_elements[i].attrib["phase4"]), float(proper_elements[i].attrib["k4"])))
          
improper_elements = database.get_all_elements_from_database("PeriodicTorsionForce/Improper")[0]
impropers = []
for i in range(len(improper_elements)):
    impropers.append((float(improper_elements[i].attrib["periodicity1"]), float(improper_elements[i].attrib["phase1"]), float(improper_elements[i].attrib["k1"])))
    
nonbonded_elements = database.get_all_elements_from_database("NonbondedForce/Atom")[0]
charges = []
vdws = []
for i in range(len(nonbonded_elements)):
    charges.append(float(nonbonded_elements[i].attrib["charge"]))
    vdws.append((float(nonbonded_elements[i].attrib["sigma"]), float(nonbonded_elements[i].attrib["epsilon"])))
    
nonbonded_elements = database.get_all_elements_from_database("NonbondedForce/Pair")[0]
pairs = []
for i in range(len(nonbonded_elements)):
    pairs.append((float(nonbonded_elements[i].attrib["attractive"]), float(nonbonded_elements[i].attrib["repulsive"])))

print(len(bond_elements), len(angle_elements), len(proper_elements), len(improper_elements), len(vdws) + len(pairs), len(charges))
print(len(sorted(set(bonds))), len(sorted(set(angles))), len(sorted(set(propers))), len(sorted(set(impropers))), len(sorted(set(vdws))) + len(sorted(set(pairs))), len(sorted(set(charges))))

