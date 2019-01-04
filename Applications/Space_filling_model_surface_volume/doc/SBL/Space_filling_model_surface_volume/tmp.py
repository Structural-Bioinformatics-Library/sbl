#! /usr/bin/python
# -*- coding: utf-8 -*-



import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

def one():
    #input filename
    ifname = "../../../demos/data/1vfb.pdb"

    # output directory
    if not os.path.exists("results"):    os.system("mkdir results")

    # check executable exists and is visible
    exe = shutil.which("sbl-vorlume-pdb.exe")
    print( ("Using executable %s" % exe) )

    # run command
    cmd = "sbl-vorlume-pdb.exe -f %s --directory results --verbose --output-prefix --log --boundary-viewer vmd" % ifname
    os.system(cmd)

    # list output files
    cmd = "ls results/"
    ofnames = os.popen(cmd).readlines()

    # find the lof file and display log file
    lfname = os.popen("find results -name *log.txt").readlines()[0].rstrip()
    log = open(lfname).readlines()
    print(log)


from SBL import PALSE
from PALSE import *

# create a DB of xml output files
database = PALSE_xml_DB()
database.load_from_directory("results",".*volumes.xml")

# from the XML files, retrive the  volume of atomic restrictions and compute the average
volumes = database.get_all_data_values_from_database("restrictions/item/total_volume", float)
volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
ave_volume = sum(volumes)/float(len(volumes))
print( ("Average volume of atomic restrictions: %s" % ave_volume) )

# from the XML files, retrive the  surface areas of atomic restrictions and compute the average
areas = database.get_all_data_values_from_database("restrictions/item/total_area", float)
areas = PALSE_DS_manipulator.convert_listoflists_to_list(areas)
ave_area = sum(areas)/float(len(areas))
print( ("Average surface area of atomic restrictions: %s" % ave_volume) )
