#! /usr/bin/python

from PALSE import *

import sys #misc system
import os
from optparse import OptionParser
import math
import matplotlib.pyplot as plt
import numpy as np
import struct
from os import listdir
from os.path import isfile, join
#for latex table generation and global report
import time
import glob

class SBL_CEA_stats_for_one_run:

    start_mins = []
    model_names = []
    nb_samples = []
    lambda_temps = []
    deltas = []
    bbox_mins = []
    bbox_meds = []
    bbox_maxs = []
    bbox_means = []
    rmsf_means = []

    re_filename = re.compile("([^\s_]+)_(\d+)samples_delta_([\d_]+)_lambda_([\d_]+)_start_(\d+)")

    def load_starting_min(filename):

        rem_filename = re_filename.search(filename)
        if rem_filename:
            SBL_CEA_stats_for_one_run.start_mins.append(rem_filename.group(5))

    def load_model_name(filename):

        rem_filename = re_filename.search(filename)
        if rem_filename:
            SBL_CEA_stats_for_one_run.model_names.append(rem_filename.group(1))

    def load_nb_samples(filename):

        rem_filename = re_filename.search(filename)
        if rem_filename:
            SBL_CEA_stats_for_one_run.nb_samples.append(rem_filename.group(2))

    def load_delta(filename):

        rem_filename = re_filename.search(filename)
        if rem_filename:
            SBL_CEA_stats_for_one_run.deltas.append(rem_filename.group(3))

    def load_lambda_temp(filename):

        rem_filename = re_filename.search(filename)
        if rem_filename:
            SBL_CEA_stats_for_one_run.lambda_temps.append(rem_filename.group(4))

    def load_bbox_values(cea_stats_db):

        bbox_values = cea_stats_db.get_all_values_from_database("sampling_diversity/bbox/item", float)
        SBL_CEA_stats_for_one_run.bbox_mins.append(bbox_values[0])
        SBL_CEA_stats_for_one_run.bbox_maxs.append(bbox_values[1])
        SBL_CEA_stats_for_one_run.bbox_meds.append(bbox_values[2])
        SBL_CEA_stats_for_one_run.bbox_means.append(bbox_values[3])

    def load_rmsf_mean(cea_stats_db):

        rmsf_values = cea_stats_db.get_all_values_from_database("sampling_diversity/rmsf/item", float)
        rmsf_mean = 0
        for x in rmsf_values:
            rmsf_mean += x
        rmsf_mean /= len(rmsf_values)
        SBL_CEA_stats_for_one_run.rmsf_means.append(rmsf_mean)

    def load(input_dir, filename):
    
        cea_stats_db = PALSE_xml_DB()
        cea_stats_db.load_from_directory(input_dir, filename)

        SBL_CEA_stats_for_one_run.load_starting_min(filename)

        SBL_CEA_stats_for_one_run.load_model_name(filename)

        SBL_CEA_stats_for_one_run.load_nb_samples(filename)

        SBL_CEA_stats_for_one_run.load_delta(filename)

        SBL_CEA_stats_for_one_run.load_lambda_temp(filename)

        SBL_CEA_stats_for_one_run.load_bbox_values(cea_stats_db)

        SBL_CEA_stats_for_one_run.load_rmsf_mean(cea_stats_db)
        
        

class SBL_CEA_stats_for_multiple_runs:

    def __init__(self, options):

        self.input_dir = ""

        self.is_stand_alone = options.is_stand_alone
        
        self.filenames = []
        if options.input_dir:
            self.input_dir = options.input_dir

            onlyfiles = [ f for f in listdir(mypath) if isfile(join(mypath,f)) ]
            for filename in onlyfiles:
                rem_cea_stats_filename = re.search(r'__cea_statistics.xml$', filename)
                if rem_cea_stats_filename:
                    self.filenames.append(rem_cea_stats_filename.group(1))
        else:
            os.path.dirname(os.path.realpath(options.cea_statistics_name))
            self.filenames.append(options.cea_statistics_name)

            
        for filename in self.filenames:
            self.load_cea_statistics(self.input_dir, filename)


    #####################################

    def load_cea_statistics(self, input_dir, filename):

        SBL_CEA_stats_for_one_run.load(input_dir, filename)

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

        return fp

    def __close_report_file__(self, fp):

        fp.write("\\end{document}\n\n")
        fp.close()

    def dump_all_runs_table(self, fp):
            
        fp.write("\\begin{tabular}{|l|l|l|l|l|l|l|l|}\n\n")
        fp.write("\hline\n")
        fp.write("Start num & $\delta$ & $\lambda_T$ & \# samples & min(Bbox) & med(Bbox) & max(Bbox) & mean(rmsf) \\\\\n")
        fp.write("\hline\n")
        for i in range(len(SBL_CEA_stats_for_one_run.model_names)):
            fp.write("%s & %.2f & %.2f & %d &.2f & %.2f & %.2f & %.2f\\\\\n" % (SBL_CEA_stats_for_one_run.start_mins[i],\
                                                                                SBL_CEA_stats_for_one_run.deltas[i],\
                                                                                SBL_CEA_stats_for_one_run.lambda_temps[i],\
                                                                                SBL_CEA_stats_for_one_run.nb_samples[i],\
                                                                                SBL_CEA_stats_for_one_run.bbox_mins[i],\
                                                                                SBL_CEA_stats_for_one_run.bbox_meds[i],\
                                                                                SBL_CEA_stats_for_one_run.bbox_maxs[i],\
                                                                                SBL_CEA_stats_for_one_run.rmsf_means[i]))
            fp.write("\hline\n")
        fp.write("\\end{tabular}\n")

    def run(self):

        fp = open("cea.tex", "w")
        self.dump_all_runs_table(fp)
        fp.close()

        if self.is_stand_alone:
            fp = self.__open_report_file__("cea-wrapper.tex")
            fp.write("\\input{cea}\n")
            self.__close_report_file__(fp)
                

## parsing the command line
 #i################################################################################


parser = OptionParser()

#input directory for several runs
parser.add_option("-D", "--Directory", dest="input_dir", help="Input directory containing a list of dirs for individual runs")
#for a single run
parser.add_option("-x", "--cea-xml-file-name", dest="cea_statistics_name", help="Load an xml file generated by a landscape explorer algo")
#print a latex wrapper to compile for visualizing the stats
parser.add_option("-w", "--wrapper", dest="is_stand_alone", action="store_true", help="Print a latex wrapper for visualizing the stats")


## Main
#i################################################################################
(options, args) = parser.parse_args()

stats = SBL_CEA_stats_for_multiple_runs(options)
stats.run()
