#! /usr/bin/python
# -*- coding: utf-8 -*-



import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

def one():
    #input filename
    ifname = ".././../../demos/data/1vfb.pdb"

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

database = PALSE_xml_DB()
database.load_from_directory("data",".*volumes.xml")
volumes = database.get_all_data_values_from_database("restrictions/item/total_volume", float)
volumes = PALSE_DS_manipulator.convert_listoflists_to_list(volumes)
print(sum(volumes)/float(len(volumes)))
