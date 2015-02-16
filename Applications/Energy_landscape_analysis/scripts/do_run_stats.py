#! /usr/bin/python

# script to run sbl-energy-landscape-analysis and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./do_run_stats.py -p -r -s -e ../src/Energy_landscape_analysis/build/sbl-energy-landscape-analysis.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/bln/transition_graphs

import os
import pdb
import sys
import re
from optparse import OptionParser
from Batch_manager import *
from PALSE import *

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    
  
## Main classes
#i################################################################################

class Energy_landscape_analysis_batch_maker:

    def __init__(self):

        self.batch_spec_file_name = "ela_batch_spec.txt"

    def prepare_batch_specification_file(self, executable_path):

        fp = open(self.batch_spec_file_name, "w")

        fp.write("EXECUTABLE %s\n\n" % executable_path)

        fp.write("IFO-ASSOC-RULE unary\n\n")

        fp.write("IFO transition-graph \".xml$\"\n\n")

        fp.write("NFO v\n")
        fp.write("NFO o\n")
        fp.write("NFO l\n")
        fp.write("NFO topology\n")
        fp.write("NFO Morse\n")
#        fp.write("NFO run-mode l\n")
        fp.write("NFO no-popup 1\n")

        fp.close()

    def make_batches(self, executable_path, regular_expression, input_directory):
        self.prepare_batch_specification_file(executable_path)
        batch = BM_Batch()
        batch.load_dataset(input_directory, regular_expression, False)
        batch.load_run_specification(self.batch_spec_file_name)

        return batch.split_per_IFO()
        
class Energy_landscape_analysis_runner:

    def run(self, batches, print_mode):

        for b in batches:
            print "Output directory is: %s" % b.get_output_directory()
            if print_mode:
                b.print_batch()
            else:
                b.run()

class Energy_landscape_analysis_stats_maker:

    def get_real_name(self, name):

        if name == "gmin":
            return "1(gmin)"
        elif name == "min1":
            return "6      "
        elif name == "min2":
            return "8      "
        elif name == "min3":
            return "142    "
        elif name == "min4":
            return "311    "
        elif name == "min5":
            return "1974   "
        elif name == "min6":
            return "7305   "
        elif name == "min7":
            return "11134  "
        elif name == "min8":
            return "12760  "
        elif name == "min9":
            return "33250  "
        else:
            return name

    def make_statistics_and_latex(self, name, data_base, fp, output_directory, prefix):

        


        nb_vertices = data_base.get_leftmost_data_values_from_database("number_of_vertices", int)[0]
        nb_edges = data_base.get_leftmost_data_values_from_database("number_of_edges", int)[0]
        nb_cycles = data_base.get_leftmost_data_values_from_database("number_of_cycles", int)[0]
        nb_cc = data_base.get_leftmost_data_values_from_database("number_of_connected_components", int)[0]
        weights = data_base.get_all_data_values_from_database("weights/item", float)[0]



        cmd = "mkdir -p FIG/ela; "
        cmd += "ps2pdf %s/%s__disconnectivity_forest.eps FIG/ela/%s__disconnectivity_forest.pdf; " % (output_directory, prefix, prefix)
        cmd += "cp %s/*persistence_diagram.pdf FIG/ela; " % output_directory
        os.system(cmd)
        PALSE_statistic_handle.Rhist2d(weights, "FIG/ela/%s__weights_histogram.ps" % prefix, "Masses", 16, 100)
        cmd = "ps2pdf FIG/ela/%s__weights_histogram.ps FIG/ela/%s__weights_histogram.pdf; " % (prefix, prefix)
        os.system(cmd)

        real_name = self.get_real_name(name)
	
        caption = "\\DGPDHM{%s}{%d}{%d}{%d}{%d}" % (real_name, nb_vertices, nb_edges, nb_cc, nb_cycles)
        
        fp.write("\\begin{figure}[H]\n")
        fp.write("\\begin{tabular}{c|c|c}\n")
        fp.write("\\includegraphics[height=4cm]{FIG/ela/%s__disconnectivity_forest} & \\includegraphics[height=4cm]{FIG/ela/%s__persistence_diagram}  & \\includegraphics[height=4cm]{FIG/ela/%s__weights_histogram}\n" % (prefix, prefix, prefix))
        fp.write("\\end{tabular}\n")
        fp.write("\\caption{%s}\n" % caption)
        fp.write("\\end{figure}\n\n\n")

    def run(self, batches):

        vertices_dict = {}
        edges_dict = {}
        flow_dict = {}

        fp = open("ela.tex", "w")
        
        for b in batches:
            data_base = PALSE_xml_DB()
            data_base.load_from_directory(b.get_output_directory(), ".*topology.xml")

            rem_min_name = re.search(r'_([^_]+_?r?\d?)_extend_g', b.get_output_directory())
#            rem_min_name = re.search(r'_([^_]+_?r?\d?)__tg', b.get_output_directory())
            min1 = rem_min_name.group(1)
            
            prefix = "no_prefix"
            for f in os.listdir(b.get_output_directory()):
                rem_DF = re.search(r'(.*)__disconnectivity_forest.eps', f)
                if rem_DF:
                    prefix = rem_DF.group(1)

            self.make_statistics_and_latex(min1, data_base, fp, b.get_output_directory(), prefix)

        fp.close()


## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-r", "--run", action="store_true", dest="run_mode", help="Run mode")
parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-s", "--statistics", action="store_true", dest="statistics_mode", help="Statistics mode")
parser.add_option("-e", "--executable-path", dest="executable_path", default="../src/Energy_landscape_analysis/sbl-energy-landscape-analysis.exe", help="Path to the executable")
parser.add_option("--regular-expression", dest="regular_expression", default=".*.xml", help="Regular expression filtering the input files")
parser.add_option("-i", "--input-directory", dest="input_directory", default = "data", help="Input directory containing the input files")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.run_mode or options.statistics_mode:
    batch_maker = Energy_landscape_analysis_batch_maker()
    batches = batch_maker.make_batches(options.executable_path, options.regular_expression, options.input_directory)

if options.run_mode:
    runner = Energy_landscape_analysis_runner()
    runner.run(batches, options.print_mode)

if options.statistics_mode:
    stats_maker = Energy_landscape_analysis_stats_maker()
    stats_maker.run(batches)
