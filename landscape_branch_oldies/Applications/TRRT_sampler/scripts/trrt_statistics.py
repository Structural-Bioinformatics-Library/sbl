#! /usr/bin/python

from PALSE import *

import sys #misc system
import os
from optparse import OptionParser
import math
from pele.utils.disconnectivity_graph import database2graph


class TRRT_statistics:

    def __init__(self, options):

        if not options.input_directory:
            print "You should provide an input directory"
            exit(1)
            
        self.trrt_tree_DB = PALSE_xml_DB()
        self.trrt_tree_DB.load_from_directory(options.input_directory,"%s" % options.file_pattern)



    def create_energy_profile(self):

        energies = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree/vertex_property/energy")
#        log_energies = []
#        for e in energies:
#            log_energies.append(math.log(e))
        PALSE_statistic_handle.Rhist2d(energies, "energy_profile.eps", "EnergyProfile")
#        PALSE_statistic_handle.Rhist2d(log_energies, "log_energy_profile.eps", "LogEnergyProfile")

        os.system("epstopdf energy_profile.eps")
#        os.system("epstopdf log_energy_profile.eps")


    def create_delta_energy_vs_lrmsd_graph(self):

        lrmsds = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree/edge_property/compare_distance")
        delta_energies = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree/edge_property/delta_energy")
 #       log_delta_energies = []
 #       for e in delta_energies:
 #           log_delta_energies.append(math.log(e))
        PALSE_statistic_handle.Rplot2d(lrmsds, delta_energies, "lrmsd_vs_delta_energy.eps", "LRMSD", "DeltaEnergy")
 #       PALSE_statistic_handle.Rplot2d(lrmsds, log_delta_energies, "lrmsd_vs_log_delta_energy.eps", "LRMSD", "LogDeltaEnergy")

        os.system("epstopdf lrmsd_vs_delta_energy.eps")
  #      os.system("epstopdf lrmsd_vs_log_delta_energy.eps")

    def generate_pdf(self, file_name):
        output_file_name = re.search(r'(.*)\.eps', file_name).group(1) + ".pdf"
        os.system("ps2pdf -dEPSCrop %s %s" % (file_name, output_file_name))


    def generate_tex(self, batch_id, output_dir, output_prefix, file_names):
        latex_file = open("%s/%s.tex" % (output_dir, self.specifier.get_name_of_batch(batch_id)), 'a')
        latex_file.write("\\begin{figure}\n\n")
        for file_name in file_names:
            input_file_name = file_name
            rem_filename = re.search(r'.*/(.*%s.*\.pdf)' % output_prefix, file_name)
            if rem_filename:
                input_file_name = rem_filename.group(1)
            latex_file.write("\\begin{center}\\includegraphics[height=6cm]{%s}\\end{center}\n\n" % input_file_name)
        latex_file.write("\\caption{%s}\n\n" % re.sub('_', '-', output_prefix))
        latex_file.write("\\end{figure}\n\n")
        latex_file.write("\\newpage\n\n")
        latex_file.close()

        latex_file = open("%s/figures.tex" % output_dir, 'a')
        latex_file.write("\\begin{figure}\n")
        for file_name in file_names:
            input_file_name = file_name
            rem_filename = re.search(r'.*/(.*%s.*\.pdf)' % output_prefix, file_name)
            if rem_filename:
                input_file_name = rem_filename.group(1)
            latex_file.write("\\begin{center}\\includegraphics[height=6cm]{%s}\\end{center}\n" % input_file_name)
        latex_file.write("\\caption{%s}\n" % re.sub('_', '-', output_prefix))
        latex_file.write("\\end{figure}\n")
        latex_file.write("\\newpage\n")
        latex_file.close()

    def run(self):

        self.create_energy_profile()
        self.create_delta_energy_vs_lrmsd_graph()

## parsing the command line
#i################################################################################


parser = OptionParser()
parser.add_option("-d", "--directory", dest="input_directory", help="Input directory containing the xml files")
parser.add_option("-f", "--file-pattern", dest="file_pattern", default=".*_tree.xml", help="File pattern for th trrt tree xml files")
parser.add_option("-m", "--mode", dest="mode", help="Run mode: run plot pdf tex")


## Main
#i################################################################################
(options, args) = parser.parse_args()
stats = TRRT_statistics(options)
stats.run()

