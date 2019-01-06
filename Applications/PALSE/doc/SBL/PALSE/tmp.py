import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

from SBL import PALSE
from PALSE import *

exe  = "sbl-vorlume-pdb.exe"
odir = "results"

idir = "../../../demos/data"
files = ["1avw.pdb", "1brs.pdb"] #, "1dfj.pdb"]
radii = [0, 1.4]

def compute_surfaces_volumes_of_pdb_files():
    for radius in radii:
        odir = "sbl-vorlume-pdb-data-radius%s" % radius
        os.system( ("mkdir %s" % odir))
        for ifile in files:
            cmd = "%s -f %s/%s --directory %s --verbose --output-prefix --log --no-water --radius %s --report-options" % (exe, idir, ifile, odir,radius)
            print
            os.system(cmd)



## PALSE, section 2.3
def exple_average_volume_by_increasing_radius():

    database = PALSE_xml_DB()
    database.load_from_directory("sbl-vorlume-pdb-data-radius0")
    database.load_from_directory("sbl-vorlume-pdb-data-radius1.4")

    # todo: add the rest

## PALSE, section 2.4
def exple_average_area_specific_residue_type():
    print("todo")


## PALSE, section 2.5
def exple_average_volume_atom_property():
    print("todo")

## PALSE, section 2.6
def distribution_residue_volumes():
    print("todo")

## PALSE, section 2.7
def PALSE_and_SQLite():

    print("todo")
    # nb: if  the batch manager is needed -> move into Batch_manager


# data generation
#compute_surfaces_volumes_of_pdb_files()
# run 2.3
exple_average_volume_by_increasing_radius()
# run 2.4
exple_average_area_specific_residue_type()
# run 2.5
exple_average_volume_atom_property()
# run 2.6
distribution_residue_volumes()
# run 2.7
PALSE_and_SQLite()
