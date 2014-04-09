#! /usr/bin/python

from PALSE import *

import sys #misc system
import os
from optparse import OptionParser
import math



class TRRT_statistics:

    def __init__(self, options):

        if not options.input_directory:
            print "You should provide an input directory"
            exit(1)
            
        self.trrt_tree_DB = PALSE_xml_DB()
        self.trrt_tree_DB.load_from_directory(options.input_directory,"%s" % options.file_pattern)


    def create_energy_profile(self, energy_profile, index):
        
        energies = self.trrt_tree_DB.get_data_values_from_elements_as_float([energy_profile], "item")

        tmp = []
        for e in energies:
            if e > 0:
                tmp.append(math.log(e))
            else:
                tmp.append(e)

        PALSE_statistic_handle.Rhist2d(tmp, "energy_profile_%d.eps" % index, "EnergyProfile%d" % index)
        os.system("ps2pdf energy_profile_%d.eps" % index)

    def create_energy_profiles(self):

        energy_profiles = self.trrt_tree_DB.get_all_elements_from_database_as_one_list("all_energies/item")
        i = 0
        for e in energy_profiles:
            i+=1
            self.create_energy_profile(e, i)


    def run(self):

        self.create_energy_profiles()


## parsing the command line
#i################################################################################


parser = OptionParser()
parser.add_option("-d", "--directory", dest="input_directory", help="Input directory containing the xml files")
parser.add_option("-f", "--file-pattern", dest="file_pattern", default=".*_profile_*.xml", help="File pattern for the energy profiles xml files")


## Main
#i################################################################################
(options, args) = parser.parse_args()
stats = TRRT_statistics(options)
stats.run()

