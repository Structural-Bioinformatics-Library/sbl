#! /usr/bin/python

from PALSE import *

import sys #misc system
import os
from optparse import OptionParser
import math
from os import listdir
from os.path import isfile, join

class SBL_CEA_stats_for_one_run:

    start_mins = []
    model_names = []
    nb_samples = []
    lambda_temps = []
    deltas = []
    nb_minima = []
    bbox_mins = []
    bbox_meds = []
    bbox_maxs = []
    bbox_means = []
    rmsf_means = []
    nb_found_minima = []
    found_minima =[]
    re_model_name = re.compile("([^\s_]+)_\d+samples_delta_[\d_]+_lambda_[\d_]+_start_\d+")
    re_nb_samples = re.compile("[^\s_]+_(\d+)samples_delta_[\d_]+_lambda_[\d_]+_start_\d+")
    re_delta = re.compile("_delta_([\d_]+)_lambda_[\d_]+_start_\d+")
    re_lambda_temp = re.compile("_delta_[\d_]+_lambda_([\d_]+)_start_\d+")
    re_start_min = re.compile("_delta_[\d_]+_lambda_[\d_]+_start_(\d+)")
    re_nb_found_minima = re.compile("\-\-\s+(\d+)\s+conformations\s+in\s+second\s+not\s+in\s+first\s+ensemble.")

    @staticmethod
    def get_real_name(name):

        if name == "0":
            return "1(gmin)"
        elif name == "1":
            return "6      "
        elif name == "2":
            return "8      "
        elif name == "3":
            return "142    "
        elif name == "4":
            return "311    "
        elif name == "5":
            return "1974   "
        elif name == "6":
            return "7305   "
        elif name == "7":
            return "11134  "
        elif name == "8":
            return "12760  "
        elif name == "9":
            return "33250  "
        else:
            return name

    @staticmethod
    def load_model_name(filename):

        matches = SBL_CEA_stats_for_one_run.re_model_name.findall(filename)
        if len(matches) > 0:
            SBL_CEA_stats_for_one_run.model_names.append(matches[0])

    @staticmethod
    def load_nb_samples(filename):

        matches = SBL_CEA_stats_for_one_run.re_nb_samples.findall(filename)
        if len(matches) > 0:          
            SBL_CEA_stats_for_one_run.nb_samples.append(int(matches[0]))

    @staticmethod
    def load_starting_min(filename):

        matches = SBL_CEA_stats_for_one_run.re_start_min.findall(filename)
        if len(matches) > 0:
            SBL_CEA_stats_for_one_run.start_mins.append(matches)

    @staticmethod
    def load_delta(filename):

        matches = SBL_CEA_stats_for_one_run.re_delta.findall(filename)
        if len(matches) > 0:
            values = []
            for m in matches:
                values.append(float(m.replace("_", ".")))
            SBL_CEA_stats_for_one_run.deltas.append(values)

    @staticmethod
    def load_lambda_temp(filename):

        matches = SBL_CEA_stats_for_one_run.re_lambda_temp.findall(filename)
        if len(matches) > 0:
            values = []
            for m in matches:
                values.append(float(m.replace("_", ".")))
            SBL_CEA_stats_for_one_run.lambda_temps.append(values)

    @staticmethod
    def load_nb_found_minima(filename):

        fp = open(filename, "r")
        for line in fp:
            rem_nb_found_minima = SBL_CEA_stats_for_one_run.re_nb_found_minima.search(line)
            if rem_nb_found_minima:
                SBL_CEA_stats_for_one_run.nb_found_minima.append(10 - int(rem_nb_found_minima.group(1)))
        fp.close()

    @staticmethod
    def load_bbox_values(cea_stats_db):

        bbox_min = cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_min", float)[0]
        SBL_CEA_stats_for_one_run.bbox_mins.append(bbox_min)
        bbox_max = cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_max", float)[0]
        SBL_CEA_stats_for_one_run.bbox_maxs.append(bbox_max)
        bbox_mean = cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_mean", float)[0]
        SBL_CEA_stats_for_one_run.bbox_means.append(bbox_mean)
        bbox_median = cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_median", float)[0]
        SBL_CEA_stats_for_one_run.bbox_meds.append(bbox_median)

    @staticmethod
    def load_rmsf_mean(cea_stats_db):

        rmsf_values = cea_stats_db.get_all_data_values_from_database("sampling_diversity/rmsf/item", float)[0]
        rmsf_mean = 0
        for x in rmsf_values:
            rmsf_mean += x
        rmsf_mean /= len(rmsf_values)
        SBL_CEA_stats_for_one_run.rmsf_means.append(rmsf_mean)

    @staticmethod
    def load_nb_minima(cea_stats_db):

        nb_minima = cea_stats_db.get_leftmost_data_values_from_database("nb_samples", int)[0]
        SBL_CEA_stats_for_one_run.nb_minima.append(nb_minima)
    @staticmethod
    def load_found_minima(filename):

        fp = open(filename, "r")
        minimas = []
        for line in fp:
            rem_line = re.search(r'\d+\s+(\d+)', line)
            if rem_line:
                minimas.append(rem_line.group(1))
            
        SBL_CEA_stats_for_one_run.found_minima.append(sorted(set(minimas)))
        print "sorted len vs real"
        print SBL_CEA_stats_for_one_run.nb_found_minima[-1]
        print len(sorted(set(minimas)))

    @staticmethod
    def load(input_dir, filename, comp_filename, comp_filename_matches):

        cea_stats_db = PALSE_xml_DB()
        cea_stats_db.load_from_directory(input_dir, filename)

        SBL_CEA_stats_for_one_run.load_starting_min(filename)

        SBL_CEA_stats_for_one_run.load_model_name(filename)

        SBL_CEA_stats_for_one_run.load_nb_samples(filename)

        SBL_CEA_stats_for_one_run.load_delta(filename)

        SBL_CEA_stats_for_one_run.load_lambda_temp(filename)

        SBL_CEA_stats_for_one_run.load_bbox_values(cea_stats_db)

        SBL_CEA_stats_for_one_run.load_rmsf_mean(cea_stats_db)

        SBL_CEA_stats_for_one_run.load_nb_minima(cea_stats_db)
        
        if comp_filename != None:
            SBL_CEA_stats_for_one_run.load_nb_found_minima(comp_filename)        
        else:
            SBL_CEA_stats_for_one_run.nb_found_minima.append(0)

        
        if comp_filename_matches != None:
            SBL_CEA_stats_for_one_run.load_found_minima(comp_filename_matches)
        else:
            SBL_CEA_stats_for_one_run.found_minima.append([])


class SBL_CEA_stats_for_multiple_runs:

    def __init__(self, options):

        self.input_dir = ""

        self.is_stand_alone = options.is_stand_alone
        self.model_name = options.model_name

        self.filenames = []
        if options.input_dir:
            self.input_dir = options.input_dir
            print self.input_dir
            onlyfiles = [ f for f in sorted(listdir(self.input_dir)) if isfile(join(self.input_dir,f)) ]
            for filename in onlyfiles:
                rem_cea_stats_filename = re.search(r'__cea_statistics\.xml', filename)
                if rem_cea_stats_filename:
                    self.filenames.append(filename)
        else:
            os.path.dirname(os.path.realpath(options.cea_statistics_name))
            self.filenames.append(options.cea_statistics_name)
        
        self.comp_filenames = []
        if options.comp_input_dir:

            onlyfiles = [ f for f in sorted(listdir(options.comp_input_dir)) if isfile(join(options.comp_input_dir,f)) ]
            for filename in onlyfiles:
                rem_cec_log_filename = re.search(r'__log\.txt', filename)
                rem_cec_out_filename = re.search(r'__symmetric_difference\.txt', filename)
                if rem_cec_log_filename:
                    self.comp_filenames.append(filename)
                if rem_cec_out_filename:
                    self.comp_filenames.append(filename)

        for filename in self.filenames:            
            #rem_instance = re.search(r'sbl-conf-ensemble-analysis.*_points_file_(.*_\d+samples_delta_\d+_\d+_lambda_\d+_\d+_start_\d+)', filename)
            rem_instance = re.search(r'sbl-conf-ensemble-analysis.*_points_file_(.*_\d+samples_delta_\d+_\d+_lambda_\d+_\d+_start_\d+_instance_\d+)', filename)
            if rem_instance:
                comp_filename_found = None
                comp_filename_matches_found= None

                for comp_filename in self.comp_filenames:
                    rem_comp_instance = re.search(r'%s.*log\.txt' % rem_instance.group(1), comp_filename)    
                    rem_comp_matches_file = re.search(r'%s.*symmetric_difference\.txt' % rem_instance.group(1), comp_filename)     
                    if rem_comp_instance:
                        comp_filename_found = comp_filename

                    if rem_comp_matches_file:
                        comp_filename_matches_found = comp_filename


                if comp_filename_found != None and comp_filename_matches_found != None:
                    self.load_cea_statistics(self.input_dir, filename, os.path.join(options.comp_input_dir, comp_filename_found), os.path.join(options.comp_input_dir, comp_filename_matches_found))
                else:
                    self.load_cea_statistics(self.input_dir, filename)
                    

    #####################################
    
    def load_cea_statistics(self, input_dir, filename, comp_filename = None, comp_matches_filename = None):
        SBL_CEA_stats_for_one_run.load(input_dir, filename, comp_filename, comp_matches_filename)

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
            
        fp.write("\\begin{tabular}{|l|l|l|l|l|l|l|l|l|}\n\n")
        fp.write("\hline\n")
        fp.write("Start num & $\\delta$ & \# samples & \# minima & min(Bbox) & med(Bbox) & max(Bbox) & mean(rmsf) & \# top-10 \\\\\n")
        fp.write("\hline\n")
        for i in range(len(SBL_CEA_stats_for_one_run.model_names)):
            if len(SBL_CEA_stats_for_one_run.deltas[i]) == 1:
                fp.write("%s & $%.2f$ & $%d$ & $%d$ & $%.2f$ & $%.2f$ & $%.2f$ & $%.2f$ & %d\\\\\n" % (SBL_CEA_stats_for_one_run.get_real_name(SBL_CEA_stats_for_one_run.start_mins[i][0]),\
                                                                                                       SBL_CEA_stats_for_one_run.deltas[i][0],\
                                                                                                       SBL_CEA_stats_for_one_run.nb_samples[i],\
                                                                                                       SBL_CEA_stats_for_one_run.nb_minima[i],\
                                                                                                       SBL_CEA_stats_for_one_run.bbox_mins[i],\
                                                                                                       SBL_CEA_stats_for_one_run.bbox_meds[i],\
                                                                                                       SBL_CEA_stats_for_one_run.bbox_maxs[i],\
                                                                                                       SBL_CEA_stats_for_one_run.rmsf_means[i],\
                                                                                                       SBL_CEA_stats_for_one_run.nb_found_minima[i]))
                if (SBL_CEA_stats_for_one_run.nb_found_minima[i] > 1) :
                    fp.write("\hline\n")
                    fp.write("\\multicolumn{9}{|r|}{(")
                    for j in range(len(SBL_CEA_stats_for_one_run.found_minima[i])):
                        fp.write("%s, " % SBL_CEA_stats_for_one_run.get_real_name(SBL_CEA_stats_for_one_run.found_minima[i][j]))
                    fp.write(")}\\\\\n")
                    
            else:   
                fp.write("(%s, %s) & $(%.2f, %.2f)$ & $%d$ & $%d$ & $%.2f$ & $%.2f$ & $%.2f$ & $%.2f$ & %d\\\\\n" % (SBL_CEA_stats_for_one_run.get_real_name(SBL_CEA_stats_for_one_run.start_mins[i][0]), SBL_CEA_stats_for_one_run.get_real_name(SBL_CEA_stats_for_one_run.start_mins[i][1]),\
                                                                                                                     SBL_CEA_stats_for_one_run.deltas[i][0], SBL_CEA_stats_for_one_run.deltas[i][1],\
                                                                                                                     SBL_CEA_stats_for_one_run.nb_samples[i],\
                                                                                                                     SBL_CEA_stats_for_one_run.nb_minima[i],\
                                                                                                                     SBL_CEA_stats_for_one_run.bbox_mins[i],\
                                                                                                                     SBL_CEA_stats_for_one_run.bbox_meds[i],\
                                                                                                                     SBL_CEA_stats_for_one_run.bbox_maxs[i],\
                                                                                                                     SBL_CEA_stats_for_one_run.rmsf_means[i],\
                                                                                                                     SBL_CEA_stats_for_one_run.nb_found_minima[i]))
                if (SBL_CEA_stats_for_one_run.nb_found_minima[i] > 1) :
                    fp.write("\hline\n")
                    fp.write("\\multicolumn{9}{|r|}{(")
                    for j in range(len(SBL_CEA_stats_for_one_run.found_minima[i])):
                        fp.write("%s, " % SBL_CEA_stats_for_one_run.get_real_name(SBL_CEA_stats_for_one_run.found_minima[i][j]))
                    fp.write(")}\\\\\n")


                
            fp.write("\hline\n")
        fp.write("\\end{tabular}\n")

    def run(self):

        fp = open("cea-%s.tex" % self.model_name, "w")
        self.dump_all_runs_table(fp)
        fp.close()

        if self.is_stand_alone:
            fp = self.__open_report_file__("cea-wrapper.tex")
            fp.write("\\small\n\n")
            fp.write("\\input{cea-%s}\n" % self.model_name)
            self.__close_report_file__(fp)
                

## parsing the command line
 #i################################################################################


parser = OptionParser()

#input directory for several runs
parser.add_option("-C", "--Comp-directory", dest="comp_input_dir", help="Input directory containing a list of log files for comparison")
parser.add_option("-D", "--Directory", dest="input_dir", help="Input directory containing a list of dirs for individual runs")
#for a single run
parser.add_option("-x", "--cea-xml-file-name", dest="cea_statistics_name", help="Load an xml file generated by a landscape explorer algo")
#print a latex wrapper to compile for visualizing the stats
parser.add_option("-w", "--wrapper", dest="is_stand_alone", action="store_true", help="Print a latex wrapper for visualizing the stats")
parser.add_option("-o", "--output-suffix", dest="model_name", default = "s", help="Output suffix of the tex file")


## Main
#i################################################################################
(options, args) = parser.parse_args()

stats = SBL_CEA_stats_for_multiple_runs(options)
stats.run()
