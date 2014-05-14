#! /usr/bin/python

from PALSE import *

import sys #misc system
import os
from optparse import OptionParser
import math
#pele stuff
from pele.utils.disconnectivity_graph import DisconnectivityGraph, database2graph
import matplotlib.pyplot as plt
from pele.storage import Database
import numpy as np
import struct

#for latex table generation and global report
import Table
import time
import glob

class Lanscape_explorer_stats_for_one_run:

    model_names = []
    initial_energies = []
    nb_mins_tomato = []
    accept_ratios = []
    nb_quenched_mins = []
    nb_common_mins_5000 = []
    nb_common_mins_10 = [] 
    energy_medians = []


    def __init__(self, options):

        self.options = options

        path =  options.input_dir.split("/")
        self.input_prefix = path[-1]

        Landscape_explorer_statistics_for_one_run.model_names.append(self.input_prefix)

        if not options.input_dir:
            print "You should provide an input directory"
            exit(1)
        self.landscape_sampler_DB = PALSE_xml_DB()

        self.quenched_mins_DB = PALSE_xml_DB()
        self.energies= []
        self.samples = {}
        self.quenched_mins = {}
        self.quenched_mins_energies = []
        self.quenched_mins_vs_wales_info = []
        self.quenched_mins_vs_wales_10_info = []
        self.energy_median = 0

        self.db = Database(db = "%s.sqlite" % self.input_prefix)

        self.output_dir = "%s/projects/proj-research/andrea-papers/tex/critical-points-sampling/bln69-results" % self.getenv("HOME")
        self.latex_wrapper_fn = ""
        self.latex_main_fn = ""
    def getenv(self, name):
        if not(name in os.environ.keys()):
            sys.exit("%s is not defined !" % name)
        else:
            return os.environ.get(name)

    def load_samples_from_binary(self, samples_filename, samples):

        with open(samples_filename, "rb") as f:
            byte = f.read(7)
           
            #header of the file
            header = ""
            for i in range(24):
                byte = f.read(1)
                header = header + struct.unpack('@c',byte)[0]
           
        
            f.read(14)
            nb_samples = struct.unpack('@I', f.read(4))[0]
            f.read(23)
            
            for i in range(nb_samples):
            
                dim = struct.unpack('@I', f.read(4))[0]
               
                #this is a 0
                f.read(8)
                
                coords = []
                for i in range(dim):
                    coords.append(struct.unpack('@d', f.read(8))[0])
                                
                ii_wales =  struct.unpack('@i', f.read(4))[0]
                ii_wales_minima_first =  struct.unpack('@i', f.read(4))[0]
                ii_wales_minima_second =  struct.unpack('@i', f.read(4))[0]
                cpt_tag_wales =  struct.unpack('@i', f.read(4))[0]
                index =  struct.unpack('@i', f.read(4))[0]

                energy = struct.unpack('@i', f.read(4))[0]

                samples[index] = coords

                energies[index] = energy

                #I do not know what is it
                f.read(10)

    
    def store_quenching_info(self, file_names):

        
        quenched_mins_filename = options.input_dir + "/raw-data/" + self.input_prefix + "_minima.bin"

        print quenched_mins_filename

        self.load_samples_from_binary(quenched_mins_filename, self.quenched_mins)

        self.quenched_mins_DB.load_from_directory(options.input_dir+"/raw-data/" ,"%s_minima.xml" % self.input_prefix)

        
        self.quenched_mins_energies = self.quenched_mins_DB.get_all_float_from_database_as_one_list("quenched_mins/item/first")

        PALSE_statistic_handle.Rhist2d(self.quenched_mins_energies, "%s/%s/quenched_mins_energy_profile.eps"  % (self.output_dir,self.input_prefix),"Quenched_minima_energies", 24)

        os.system("ps2pdf -dEPSCrop %s/%s/quenched_mins_energy_profile.eps %s/%s/quenched_mins_energy_profile.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))

        file_names.append("quenched_mins_energy_profile")

             
    def store_quenching_vs_wales_info(self, file_names):

        quenched_mins_filename_base = options.input_dir + "/raw-data/" + self.input_prefix

        quenched_mins_filename = quenched_mins_filename_base + "_minima.bin"

        print quenched_mins_filename

        self.load_samples_from_binary(quenched_mins_filename, self.quenched_mins, self.quenched_mins_energies)
        
        Landscape_explorer_statistics_for_one_run.nb_quenched_mins.append(len(self.quenched_mins_energies))

        PALSE_statistic_handle.Rhist2d(self.quenched_mins_energies, "%s/%s/quenched_mins_energy_profile.eps"  % (self.output_dir,self.input_prefix),"Quenched_minima_energies", 24)
        
        os.system("ps2pdf -dEPSCrop %s/%s/quenched_mins_energy_profile.eps %s/%s/quenched_mins_energy_profile.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))

        file_names.append("quenched_mins_energy_profile")

        comp_quenched_mins_filename1 = quenched_mins_filename_base + "_minima_vs_wales_top5000.txt"       
        comp_quenched_mins_filename2 = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_samples_vs_wales_10.txt"

        

        #store the comparison info
        fp = open(comp_quenched_mins_filename1, "r" )
        for line in fp:
            self.quenched_mins_vs_wales_5000_info.append(line)
            
        fp.close()
        fp = open(comp_quenched_mins_filename2, "r" )
        for line in fp:
            self.quenched_mins_vs_wales_10_info.append(line)
        fp.close()

        line = self.quenched_mins_vs_wales_5000_info[-1]
        vals = line.split(" ",3)
        Landscape_explorer_statistics_for_one_run.nb_common_mins_5000.append(int(vals[0]))

        line = self.quenched_mins_vs_wales_10_info[-1]
        vals = line.split(" ",3)
        Landscape_explorer_statistics_for_one_run.nb_common_mins_10.append(int(vals[0]))


    def create_energy_profile(self, file_names, energies):

        PALSE_statistic_handle.Rhist2d(energies, "%s/%s/energy_profile.eps"  % (self.output_dir,self.input_prefix),"EnergyProfile", 24)
        energies_np = np.array(energies)
        Landscape_explorer_statistics_for_one_run.energy_medians.append(np.median(energies_np))
        os.system("ps2pdf -dEPSCrop %s/%s/energy_profile.eps %s/%s/energy_profile.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))
        file_names.append("energy_profile")


    def store_accept_statistics(self, accept_info):

        acceptances_metro = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("accept/num_accepted_metro")
        rejected_metro = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("accept/num_rejected")
        acceptances = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("accept/num_decrease")
        if acceptances_metro[0] + rejected_metro[0] == 0:
            metro_criterion = "NAN"
        else:
            metro_criterion = float(acceptances_metro[0]) / (float(acceptances_metro[0]) + float(rejected_metro[0]))

        if self.options.extend_mode == "a" or self.options.extend_mode == "g":

            number_of_moveset = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/number_of_moveset")[0]
            number_of_extend = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/number_of_extend")[0]
            average_of_extend = 0
            if number_of_extend > 0:
                average_of_extend = float(number_of_moveset) / float(number_of_extend)


            accept_info.append([acceptances[0] - acceptances_metro[0], acceptances_metro[0], rejected_metro[0], metro_criterion, number_of_moveset, number_of_extend, average_of_extend])
        else:
            accept_info.append([acceptances[0] - acceptances_metro[0], acceptances_metro[0], rejected_metro[0], metro_criterion,0,0,0])
    
    def store_stop_statistics(self, stop_info):

        nb_of_samples = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("stop/num_samples")
        explore_time = self.landscape_sampler_DB.get_leftmost_data_values_from_database_as_integer("stop/explore_time")

        stop_info.append([nb_of_samples, explore_time])
        
    def run_explore(self)   :

        cmd = "%s.exe -f  %s -e %s" % (self.option.application_name , self.options.config_file_name, self.options.extend_mode)

        os.system(cmd)     


    def run_assessment(self)  :


        quenched_mins_filename = options.input_dir + "/raw-data/" + self.input_prefix + "_minima.bin"



        wales_filename1 = "bln_sampler/wales_top5000.txt"
        wales_filename2 = "bln_sampler/wales_top10.txt"

        cmd = "%s.exe -s %s -w %s -e -100" % (self.options.application_name, quenched_mins_filename , wales_filename1)
        os.system(cmd)    
        
        cmd = "%s.exe -s %s -w %s -e -100" % (self.options.application_name, quenched_mins_filename , wales_filename2)
        os.system(cmd)  
    

    def latex_wrapper(self):
        fp = open(self.latex_wrapper_fn, 'w')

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
        fp.write("\\input{ %s}\n\n" % self.latex_main_fn);

        fp.write("\\end{document}\n\n")
        fp.close()
  
    def latex_main(self,hist_file_names):

        fp = open(self.latex_main_fn, 'w')
       
        accept_stats = []
        stop_stats = []

        time = self.store_trrt_time()
        initial_energy = self.store_initial_energy()

        self.store_accept_test_stats(accept_stats)

        nb_samples = self.store_stop_criterion_stats(stop_stats)
        
        fp.write("This run has generated :\n")
        fp.write("\\begin{itemize}\n")
        fp.write("\\item nb of samples:  ")
        fp.write("\\item initial point of energy:%s\n"% initial_energy)
        fp.write("\\item energy decrease points :%s\n" % statistics_ar[0][0])
        fp.write("\\item energy increase accepted points :%s\n" % statistics_ar[0][1])
        fp.write("\\item energy increase rejected points :%s\n" % statistics_ar[0][2])
        fp.write("\\item energy increase ratio of accepted points :%s\n" % statistics_ar[0][3])

        Landscape_explorer_statistics_for_one_run.accept_ratios.append(statistics_ar[0][3])

        fp.write("\\item average of iterations to find a moveset satisfying the neighborhood point:%s\n" % statistics_ar[0][6])

        fp.write("\\end{itemize}\n")
        fp.write("The time spent to generate a sample by the algorithm  :%s\n" % time/nb_samples)

        if (self.options.quench_info):

            if self.options.mode == "assess-no-tomato":
                fp.write("When quenching all samples, we obtain:\n")
                fp.write("\\begin{itemize}\n")
                fp.write("\\item (matched minima, algo-wales, wales-algo) $E < -100 $: %s " % self.quenched_mins_vs_wales_info[-1])
                fp.write("\\item (matched minima, algo-wales, wales-algo) wales top  10 structures : %s " % self.quenched_mins_vs_wales_10_info[-1])
                # fp.write("\\item matched minima  with $E < -100$ (energy; distance; energy-wales) : ")
                fp.write("\\item matched minima top ten (energy; distance; energy-wales) : ")

            if ( self.options.mode == "run" or self.options.mode == "assess" or self.options.mode == "latex" or self.options.mode == "assess-no-tomato"):
                for line in self.quenched_mins_vs_wales_10_info:
                    fp.write("%s ; " % line)

            fp.write("\n")
            fp.write("\\end{itemize}\n")


        print hist_file_names
        for file_name in hist_file_names:
            input_file_name = file_name
            fp.write("\\begin{figure}\n\n")
            fp.write("\\begin{center}\\includegraphics[height=6cm]{%s/%s/%s}\\end{center}\n\n" % (self.output_dir,self.input_prefix,input_file_name))
            fp.write("\\caption{%s}\n\n" % re.sub('_', '-', self.input_prefix))
            fp.write("\\end{figure}\n\n")
        fp.close()

       
    def generate_tex(self, input_prefix, hist_file_names):
        
        # fn: filename; fp: file pointer
        self.latex_wrapper_fn= "%s/%s/report.tex" % (self.output_dir,self.input_prefix)
        self.latex_main_fn = "%s/%s/report-main.tex" % (self.output_dir,self.input_prefix)
        self.latex_main(hist_file_names)
        self.latex_wrapper()

     
    def run(self):

        os.system("mkdir %s/%s" % (self.output_dir,self.input_prefix))
        # run it all

        if self.options.mode == "run":

            self.run_explorer()
            self.run_assessment()
            hist_file_names = []

            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin")
            self.landscape_sampler_DB.load_from_directory(options.input_dir,"raw-data/%s_landscape_sampler.xml"% self.input_prefix)

            # generate histograms/plots

            self.create_energy_profile(hist_file_names)

            # generate the tex file

            self.generate_tex(self.input_prefix,hist_file_names)

        # run the explorer and generate tex

        if self.options.mode == "explore":

            self.run_explorer()

            hist_file_names = []

            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin")
            self.landscape_sampler_DB.load_from_directory(options.input_dir,"raw-data/%s_landscape_sampler.xml"% self.input_prefix)

            # generate histograms/plots

            self.create_energy_profile(hist_file_names)

            # generate the tex file

            self.generate_tex(self.input_prefix,hist_file_names)

        # run just the assessment
        if self.options.mode == "assess":

            self.run_assessment()
            hist_file_names = []          
            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin",self.samples, self.energies)
            self.landscape_sampler_DB.load_from_directory(options.input_dir+"/raw-data/","%s_landscape_sampler.xml" % self.input_prefix)

            self.create_energy_profile(hist_file_names)

            if (self.options.quench_info):
                self.store_quenching_vs_wales_info(hist_file_names)

            self.generate_tex(self.input_prefix,hist_file_names)


        # assessment assuming landscape explorer and assessment files are available

        if self.options.mode == "latex":

            hist_file_names = []          

            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin",self.samples)

            self.landscape_sampler_DB.load_from_directory(options.input_dir+"/raw-data/","%s_landscape_sampler.xml" % self.input_prefix)

            self.create_energy_profile(hist_file_names)

            if (self.options.quench_info):
                self.store_quenching_vs_wales_info(hist_file_names)

            self.generate_tex(self.input_prefix,hist_file_names)

 #i################################################################################

class Landscape_explorer_statistics:

    def __init__(self, options):

        self.options = options
        self.output_dir = "%s/projects/proj-research/andrea-papers/tex/critical-points-sampling/bln69-results" % self.getenv("HOME")

    def getenv(self, name):
        if not(name in os.environ.keys()):
            sys.exit("%s is not defined !" % name)
        else:
            return os.environ.get(name)

    def dump_all_runs_table(self, fp):
            
        print "dumping the table"
        fp.write("\\begin{tabular}{|l|l|l|l|l|l|}\n\n")
        fp.write("\hline\n")
        fp.write("$E_{0}$ & $E_{med}$ accept ratio & $mins_q$ & $mins_m top 5000$ & $mins_m$ top 10 \\\\\n")
        print len(Landscape_explorer_statistics_for_one_run.model_names)
        print len(Landscape_explorer_statistics_for_one_run.initial_energies)
        print len(Landscape_explorer_statistics_for_one_run.accept_ratios)
        print len(Landscape_explorer_statistics_for_one_run.nb_quenched_mins),
        print len(Landscape_explorer_statistics_for_one_run.nb_common_mins_5000)
        print len(Landscape_explorer_statistics_for_one_run.nb_common_mins_10)
        for i in range(len(Landscape_explorer_statistics_for_one_run.model_names)):
            fp.write("\hline\n")
            fp.write("\\multicolumn{6}{|c|}{%s} \\\\\n" % self.convert_model_name_to_latex_string(Landscape_explorer_statistics_for_one_run.model_names[i]))
            fp.write("\hline\n")
            print Landscape_explorer_statistics_for_one_run.model_names[i], Landscape_explorer_statistics_for_one_run.initial_energies[i], Landscape_explorer_statistics_for_one_run.accept_ratios[i], Landscape_explorer_statistics_for_one_run.nb_quenched_mins[i], Landscape_explorer_statistics_for_one_run.nb_common_mins_5000[i], Landscape_explorer_statistics_for_one_run.nb_common_mins_10[i]
            fp.write("%.2f & %.2f & %.2f & %s & %s & %s\\\\\n" % (Landscape_explorer_statistics_for_one_run.initial_energies[i], Landscape_explorer_statistics_for_one_run.energy_medians[i], Landscape_explorer_statistics_for_one_run.accept_ratios[i], Landscape_explorer_statistics_for_one_run.nb_quenched_mins[i], Landscape_explorer_statistics_for_one_run.nb_common_mins_5000[i], Landscape_explorer_statistics_for_one_run.nb_common_mins_10[i]))
            fp.write("\hline\n")
            fp.write("\\end{tabular}\n")
            
            
    def dump_tex_report(self):
        fp = open("%s/report_all_quench_%s.tex" % (self.output_dir, time.strftime("%d_%m")), 'w')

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


        for model in Landscape_explorer_statistics_for_one_run.model_names: 
            
            latex_main_fn = "%s/%s/report-main.tex" % (self.output_dir, model)
            print latex_main_fn
            fp.write("\\section{ %s}\n\n" % self.convert_model_name_to_latex_string(model))
            fp.write("\\input{ %s}\n\n" % latex_main_fn)

        self.dump_all_runs_table(fp)

        fp.write("\\end{document}\n\n")
        fp.close()
    def convert_model_name_to_latex_string(self, model):
        string_latex = model.replace("_","-")
        return string_latex
    def convert_model_name_to_latex_string_bis(self, model):
        list_params = model.split("_");
        print list_params
        model_name = list_params[0]
        nb_samples = list_params[1]
        nb_samples = nb_samples.replace("samples","")
        delta = ""
        lambda_t = ""
        start = ""
        for i in range(len(list_params)):
            if list_params[i] == "delta":
                if list_params[i+2] == "lambda":
                    delta = list_params[i+1]
                else: 
                    delta = list_params[i+1] +"."+ list_params[i+2]
            if list_params[i] == "delta":
                if list_params[i+2] == "start":
                    lambda_t = list_params[i+1]
                else: 
                    lambda_t = list_params[i+1] +"."+ list_params[i+2]
            if  list_params[i] == "start":   
                start = list_params[i+1]

        string_latex = "$(%s; %s; %s; %s; %s)$" %(model_name,nb_samples,delta,lambda_t,start)
        return string_latex

    def run(self):
        if (options.input_dir is not None):
            print options.input_dir
                            
            stats_for_one_run = Landscape_explorer_statistics_for_one_run(options)
            stats_for_one_run.run()

        if (options.input_Dir is not None):
            
            self.model_names = glob.glob("%s/bln69*" % options.input_Dir)
            print "I'm going to run the statistics for %s director(y)ies" % len(self.model_names)
            for model in self.model_names: 
                self.options.input_dir = model
                print model
                stats_for_one_run = Landscape_explorer_statistics_for_one_run(self.options)
                stats_for_one_run.run()
            self.dump_tex_report()




## parsing the command line
 #i################################################################################


parser = OptionParser()

# mode
# assessment: note that (4) requires -d or -D
parser.add_option("-D", "--Directory", dest="input_Dir", help="Input directory containing a list of dirs for individual runs")
parser.add_option("-d", "--directory", dest="input_dir", help="Input directory containing the xml files")


# xfc: andrea, please triple check... you need to insist to convince me
parser.add_option("-m", "--mode", dest="mode", help="Run mode: (1) run a landscape explorer  (2) run assessment with available files generated by a landscape explorer algo (3)  generate the tex from available files ")

# information added from the previous line: 
# xfc: remove since we have it from the individual options run  / tomato  / assessment / latex
parser.add_option("-a", "--application-name", dest="application_name", help="The name of the application to launch: BH, TRRT-QP, TRRT-MS-QP, TRRT-MS-Q, TRRT-STRA")

# options for Landscape explorer algo
# xfc: plug option for trrt run
parser.add_option("-c", "--config-file-name", dest="config_file_name", help="Config file name for run sampler")
parser.add_option("-e", "--extend-mode", dest="extend_mode",default = "a", help="Extend mode for trrt sampler")
parser.add_option("-x", "--explorer-file-name", dest="explorer_file_name", help="Load an xml file generated by a landscape explorer algo")

# options for assessment
parser.add_option("-E", "--energy-level", dest="energy_level",default = "", help="Energy level for the sqlite database")
parser.add_option("-q", "--quenching-info", dest="quench_info",action="store_true",default=False, help="Analyse the information obtained from quenching")


## Main
#i################################################################################
(options, args) = parser.parse_args()

stats = Landscape_explorer_statistics(options)
stats.run()

