#! /usr/bin/python

# script to run sbl-conformational-analysis and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./do_run_stats.py -p -r -s -e ../src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/stratified-results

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

class Conformational_ensemble_analysis_batch_maker:

    def __init__(self):

        self.batch_spec_file_name = "cea_batch_spec.txt"

    def prepare_batch_specification_file(self, executable_path):

        fp = open(self.batch_spec_file_name, "w")

        fp.write("EXECUTABLE %s\n\n" % executable_path)

        fp.write("IFO-ASSOC-RULE unary\n\n")

        fp.write("IFO points-file \"minima.txt$\"\n\n")

        fp.write("NFO v\n")
#        fp.write("NFO o\n")
        fp.write("NFO l\n")
        fp.write("NFO sampling-div\n")
        fp.write("NFO nng-builder\n")
        fp.write("NFO mst\n")
        fp.write("NFO mtb\n")

        fp.write("NFO num-neighbors 10\n")
        fp.write("NFO nng-connected 15\n")
        fp.write("NFO no-popup 1\n")

        fp.close()

    def make_batches(self, executable_path, regular_expression, input_directory):
        self.prepare_batch_specification_file(executable_path)
        batch = BM_Batch()
        batch.load_dataset(input_directory, regular_expression, False)
        batch.load_run_specification(self.batch_spec_file_name)

        return batch.split_per_IFO()
        
class Conformational_ensemble_analysis_runner:

    def run(self, batches, print_mode):

        for b in batches:
            print "Output directory is: %s" % b.get_output_directory()
            if print_mode:
                b.print_batch()
            else:
                b.run()

class Conformational_ensemble_analysis_stats_maker:

    def __init(self):

        self.model_report_filename_suffix = "report-main"
        self.main_table_filename_suffix   = "all-runs-table"

#Make analysis for one model:
###################################################

    def __make_model_report__(self, output_dir, model_name):

        print "Redo the stats on each explorer: to be moved in Landscape_explorer scripts folder..."
        filename = "%s/%s/%s.tex" % (output_dir, model_name, self.model_report_filename_suffix)
        fp = open(filename, 'w')
        fp.close()

#Make analysis over all runs:
###################################################

    def __make_all_runs_analysis__(self, output_dir):

        filename = "%s/%s.tex" % (output_dir, model_name, self.main_table_filename_suffix)
        fp = open(filename, 'w')

        print "dumping the table"
        fp.write("\\begin{tabular}{|l|l|l|l|l|l|}\n\n")
        fp.write("\hline\n")
        fp.write("$E_{0}$ & $E_{med}$ accept ratio & $mins_q$ & $mins_m top 5000$ & $mins_m$ top 10 \\\\\n")
        print len(Landscape_explorer_stats_for_one_run.model_names)
        print len(Landscape_explorer_stats_for_one_run.initial_energies)
        print len(Landscape_explorer_stats_for_one_run.accept_ratios)
        print len(Landscape_explorer_stats_for_one_run.nb_quenched_mins),
        print len(Landscape_explorer_stats_for_one_run.nb_common_mins_5000)
        print len(Landscape_explorer_stats_for_one_run.nb_common_mins_10)
        for i in range(len(Landscape_explorer_stats_for_one_run.model_names)):
            fp.write("\hline\n")
            fp.write("\\multicolumn{6}{|c|}{%s} \\\\\n" % self.convert_model_name_to_latex_string(Landscape_explorer_stats_for_one_run.model_names[i]))
            fp.write("\hline\n")
            print Landscape_explorer_stats_for_one_run.model_names[i], Landscape_explorer_stats_for_one_run.initial_energies[i], Landscape_explorer_stats_for_one_run.accept_ratios[i], Landscape_explorer_stats_for_one_run.nb_quenched_mins[i], Landscape_explorer_stats_for_one_run.nb_common_mins_5000[i], Landscape_explorer_stats_for_one_run.nb_common_mins_10[i]
            fp.write("%.2f & %.2f & %.2f & %s & %s & %s\\\\\n" % (Landscape_explorer_stats_for_one_run.initial_energies[i], Landscape_explorer_stats_for_one_run.energy_medians[i], Landscape_explorer_stats_for_one_run.accept_ratios[i], Landscape_explorer_stats_for_one_run.nb_quenched_mins[i], Landscape_explorer_stats_for_one_run.nb_common_mins_5000[i], Landscape_explorer_stats_for_one_run.nb_common_mins_10[i]))
            fp.write("\hline\n")
            fp.write("\\end{tabular}\n")
            
        fp.close()

#Make the report file:  
###################################################

    def __open_report_file__(self, filename):
        fp = open(filename, 'w')

        fp.write("\\documentclass{article}\n")
        fp.write("\\usepackage{graphicx}\n")
        fp.write("\\usepackage{float}\n")
        fp.write("\\usepackage{rotating}\n")
        fp.write("\\usepackage{xspace}\n")

        fp.write("\\usepackage{soul}\n")
        fp.write("\\usepackage[utf8]{inputenc}\n")
        fp.write("\\usepackage[usenames,dvipsnames]{color} % beamer: no\n")
        fp.write("\\usepackage[usenames,dvipsnames]{color} % beamer: no\n")
        fp.write("\\usepackage{manfnt}\n")
        fp.write("\\usepackage{wasysym}\n")

        fp.write("\\setlength{\\voffset}{-1.5cm}\n")
        fp.write("\\textheight 24cm\n")
        fp.write("\\topmargin 0.5cm\n")
        fp.write("\\textwidth 16cm\n")
        fp.write("\\oddsidemargin 0.5cm\n")
        fp.write("\\evensidemargin 0cm\n\n")

        fp.write("\\begin{document}\n\n")
        fp.write("\\tableofcontents\n\n")

        return fp

    def __convert_model_name_to_latex_string__(self, model_name):
        string_latex = model.replace("_","-")
        return string_latex

    def __add_model_analysis_to_report_file__(self, output_dir, model_name, fp):

        filename = "%s/%s/%s.tex" % (output_dir, model_name, self.model_report_filename_suffix)
        fp.write("\\section{ %s}\n\n" % self.__convert_model_name_to_latex_string__(model_name))
        fp.write("\\input{ %s}\n\n" % filename)

        return fp

    def __add_runs_analysis_to_report_file__(self, output_dir, model_name, fp):

        filename = "%s/all-runs-table.tex" % (output_dir)
        fp.write("\\section{All runs analysis}\n\n")
        fp.write("\\input{ %s}\n\n" % filename)

        return fp

    def __close_report_file__(self, fp):
        fp.write("\\end{document}\n\n")
        fp.close()

#Run the anlysis
###################################################

    def run(self, batches):

        return False



## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-r", "--run", action="store_true", dest="run_mode", help="Run mode")
parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-s", "--statistics", action="store_true", dest="statistics_mode", help="Statistics mode")
parser.add_option("-e", "--executable-path", dest="executable_path", default="../src/Conformational_ensemble_analysis/sbl-conf-ensemble-analysis.exe", help="Path to the executable")
parser.add_option("--regular-expression", dest="regular_expression", default=".*.xml", help="Regular expression filtering the input files")
parser.add_option("-i", "--input-directory", dest="input_directory", default = "data", help="Input directory containing the input files")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.run_mode or options.statistics_mode:
    batch_maker = Conformational_ensemble_analysis_batch_maker()
    batches = batch_maker.make_batches(options.executable_path, options.regular_expression, options.input_directory)

if options.run_mode:
    runner = Conformational_ensemble_analysis_runner()
    runner.run(batches, options.print_mode)

if options.statistics_mode:
    stats_maker = Conformational_ensemble_analysis_stats_maker()
    stats_maker.run(batches)
