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

class TRRT_statistics_for_one_run:

    model_names = []
    initial_energies = []
    nb_mins_tomato = []
    accept_ratios = []
    nb_quenched_mins = []
    nb_common_mins = []
    nb_common_mins_10_ss = [] 
    energy_medians = []
    def __init__(self, options):

        self.options = options

        path =  options.input_dir.split("/")
        self.input_prefix = path[-1]

        TRRT_statistics_for_one_run.model_names.append(self.input_prefix)

        if not options.input_dir:
            print "You should provide an input directory"
            exit(1)
        self.trrt_tree_DB = PALSE_xml_DB()

        self.quenched_mins_DB = PALSE_xml_DB()

        self.samples = {}
        self.quenched_mins = {}
        self.quenched_mins_energies = []
        self.quenched_mins_vs_wales_info = []
        self.quenched_mins_vs_wales_10_ss_info = []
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

                samples[index] = coords

                #I do not know what is it
                f.read(10)

    
    def store_quenching_info(self, file_names):

        quenched_mins_filename = ""
        
        if self.options.mode == "assess-no-tomato":
            quenched_mins_filename = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_samples.bin"

        else: 
            quenched_mins_filename = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_mins.bin"

        print quenched_mins_filename
        self.load_samples_from_binary(quenched_mins_filename, self.quenched_mins)
        if self.options.mode == "assess-no-tomato":
            self.quenched_mins_DB.load_from_directory(options.input_dir+"/raw-data/" ,"%s_quenched_samples.xml" % self.input_prefix)
        else: 
            self.quenched_mins_DB.load_from_directory(options.input_dir+"/raw-data/" ,"%s_quenched_mins.xml" % self.input_prefix)

        
        self.quenched_mins_energies = self.quenched_mins_DB.get_all_float_from_database_as_one_list("quenched_mins/item/first")

        PALSE_statistic_handle.Rhist2d(self.quenched_mins_energies, "%s/%s/quenched_mins_energy_profile.eps"  % (self.output_dir,self.input_prefix),"Quenched_minima_energies", 24)
        os.system("ps2pdf -dEPSCrop %s/%s/quenched_mins_energy_profile.eps %s/%s/quenched_mins_energy_profile.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))
        file_names.append("quenched_mins_energy_profile")

        

      #  samples = self.quenched_mins_DB.get_all_elements_from_database_as_one_list("quenched_mins/item")
       # for sample in samples :
          #  instance_index = self.trrt_tree_DB.get_data_values_from_elements_as_integer([sample], "critical_point/base/instance_index")[0]
          #  instance_index = self.trrt_tree_DB.get_data_values_from_elements_as_integer([sample], "second")[0]
          #  energy = self.get_all_float_from_database_as_one_listtrrt_tree_DB.get_data_values_from_elements_as_float([sample], "first")
          #  energies.append(energy)
          #  critical_points.append([index, energy, self.quenched_mins[instance_index]])
        
    def store_quenching_vs_wales_info(self, file_names):

        quenched_mins_filename_base = options.input_dir + "/raw-data/" + self.input_prefix
        quenched_mins_filename = ""
        if self.options.mode == "assess-no-tomato":
            quenched_mins_filename = quenched_mins_filename_base + "_quenched_samples.bin"

        else: 
            quenched_mins_filename = quenched_mins_filename_base + "_quenched_mins.bin"

        print quenched_mins_filename

        self.load_samples_from_binary(quenched_mins_filename, self.quenched_mins)
        if self.options.mode == "assess-no-tomato":
            self.quenched_mins_DB.load_from_directory(options.input_dir+"/raw-data/" ,"%s_quenched_samples.xml" % self.input_prefix)
        else: 
            self.quenched_mins_DB.load_from_directory(options.input_dir+"/raw-data/" ,"%s_quenched_mins.xml" % self.input_prefix)

        self.quenched_mins_energies = self.quenched_mins_DB.get_all_float_from_database_as_one_list("quenched_mins/item/first")
        
        TRRT_statistics_for_one_run.nb_quenched_mins.append(len(self.quenched_mins_energies))

        PALSE_statistic_handle.Rhist2d(self.quenched_mins_energies, "%s/%s/quenched_mins_energy_profile.eps"  % (self.output_dir,self.input_prefix),"Quenched_minima_energies", 24)
        
        os.system("ps2pdf -dEPSCrop %s/%s/quenched_mins_energy_profile.eps %s/%s/quenched_mins_energy_profile.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))
        file_names.append("quenched_mins_energy_profile")

        if self.options.mode == "assess-no-tomato":

            comp_quenched_mins_filename = quenched_mins_filename_base + "_quenched_samples_vs_wales_threshold_m100.txt"       
        else: 
            comp_quenched_mins_filename = quenched_mins_filename_base + "_quenched_mins_vs_wales_threshold_m100.txt"       

        if self.options.mode == "assess-no-tomato":
   
            comp_quenched_mins_filename2 = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_samples_vs_wales_10_ss.txt"
        else: 
            comp_quenched_mins_filename2 = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_mins_vs_wales_10_ss.txt"
        

        #store the comparison info
        fp = open(comp_quenched_mins_filename, "r" )
        for line in fp:
            self.quenched_mins_vs_wales_info.append(line)
            
        fp.close()
        fp = open(comp_quenched_mins_filename2, "r" )
        for line in fp:
            self.quenched_mins_vs_wales_10_ss_info.append(line)
        fp.close()
        line = self.quenched_mins_vs_wales_info[-1]
        vals = line.split(" ",3)
        TRRT_statistics_for_one_run.nb_common_mins.append(int(vals[0]))

        line = self.quenched_mins_vs_wales_10_ss_info[-1]
        vals = line.split(" ",3)
        TRRT_statistics_for_one_run.nb_common_mins_10_ss.append(int(vals[0]))



    #imported from palse
    def Rplot2d_with_diag_line(l1, l2, ofilename, name1='l1', name2='l2'):
            #setting up R object
        rcommand1 = "postscript(\""+ofilename+"\")"
        robjects.r(rcommand1)
        x_R = robjects.FloatVector(l1)
        y_R = robjects.FloatVector(l2)
        robjects.globalenv[name1] = x_R
        robjects.globalenv[name2] = y_R
        string_plot = "plot("+name1+","+name2+", pch=4)"
        robjects.r(string_plot)
        robjects.abline(0,1,col="red")
        robjects.r("dev.off()")

    def create_energy_profile(self, file_names):

        energies = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree_sampler/tree/vertex_property/energy")
        #        log_energies = []
        #        for e in energies:
        #            log_energies.append(math.log(e))
       # print energies
        PALSE_statistic_handle.Rhist2d(energies, "%s/%s/energy_profile.eps"  % (self.output_dir,self.input_prefix),"EnergyProfile", 24)
        energies_np = np.array(energies)
        TRRT_statistics_for_one_run.energy_medians.append(np.median(energies_np))
#        PALSE_statistic_handle.Rhist2d(log_energies, "log_energy_profile.eps", "LogEnergyProfile")

        os.system("ps2pdf -dEPSCrop %s/%s/energy_profile.eps %s/%s/energy_profile.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))
        file_names.append("energy_profile")
#        os.system("epstopdf log_energy_profile.eps")


    def create_delta_energy_vs_lrmsd_graph(self, file_names):

        lrmsds = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree_sampler/tree/edge_property/compare_distance")
        delta_energies = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree_sampler/tree/edge_property/delta_energy")
 #       log_delta_energies = []
 #       for e in delta_energies:
 #           log_delta_energies.append(math.log(e))
        PALSE_statistic_handle.Rplot2d(lrmsds, delta_energies, "%s/%s/lrmsd_vs_delta_energy.eps" %(self.output_dir, self.input_prefix), "LRMSD", "DeltaEnergy", 24)
 #       PALSE_statistic_handle.Rplot2d(lrmsds, log_delta_energies, "lrmsd_vs_log_delta_energy.eps", "LRMSD", "LogDeltaEnergy")

        os.system("ps2pdf -dEPSCrop %s/%s/lrmsd_vs_delta_energy.eps %s/%s/lrmsd_vs_delta_energy.pdf" % (self.output_dir, self.input_prefix,self.output_dir, self.input_prefix))
        file_names.append("lrmsd_vs_delta_energy" )

  #      os.system("epstopdf lrmsd_vs_log_delta_energy.eps")
    def store_tomato_statistics(self,statistics_tomato):
        nb_cc = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("nn_graph_ccs")
        nb_min = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("nb_tomato_minima")
        nb_saddles = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("nb_tomato_saddle_1")
        statistics_tomato.append([nb_cc,nb_min,nb_saddles])

    def plot_persistence_diagram(self):
        birth_cc = self.trrt_tree_DB.get_all_float_from_database_as_one_list("persistence_intervals/item/first")
        death_cc = self.trrt_tree_DB.get_all_float_from_database_as_one_list("persistence_intervals/item/second")
        pd_filename ="PD.pdf"
        Rplot2D_with_line(birth_cc,death_cc,pd_filename ,"Birth connected components", "Death connected components")

    def convert_tomato_diagrams_to_pdf(self, file_names):
        pd_filename ="PD"
        dt_filename ="DG"
        os.system("ps2pdf -dEPSCrop %s/stats-tomato/tomato_%s_PD.eps %s/%s/PD.pdf" % (self.options.input_dir,self.input_prefix,self.output_dir,self.input_prefix))

     #   self.create_database_of_minima_and_transition_states()
        #self.create_disconnectivity_tree_with_pele_from_database()
        #os.system("ps2pdf -dEPSCrop %s/%s/DG.eps" %self.input_prefix)
        file_names.append(pd_filename)
        #file_names.append(dt_filename)

    def store_metropolis_ratios_and_extend_statistics(self, statistics_ar):

        acceptances_metro = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/num_accepted_metro")
        rejected_metro = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/num_rejected")
        acceptances = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/tree/V")
        if acceptances_metro[0] + rejected_metro[0] == 0:
            metro_criterion = "NAN"
        else:
            metro_criterion = float(acceptances_metro[0]) / (float(acceptances_metro[0]) + float(rejected_metro[0]))

        if self.options.extend_mode == "a" or self.options.extend_mode == "g":

            number_of_moveset = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/number_of_moveset")[0]
            number_of_extend = self.trrt_tree_DB.get_leftmost_data_values_from_database_as_integer("tree_sampler/number_of_extend")[0]
            average_of_extend = 0
            if number_of_extend > 0:
                average_of_extend = float(number_of_moveset) / float(number_of_extend)


            statistics_ar.append([acceptances[0] - acceptances_metro[0], acceptances_metro[0], rejected_metro[0], metro_criterion, number_of_moveset, number_of_extend, average_of_extend])
        else:
            statistics_ar.append([acceptances[0] - acceptances_metro[0], acceptances_metro[0], rejected_metro[0], metro_criterion,0,0,0])


    def create_database_of_minima_and_transition_states(self):
        critical_points = []
        samples = self.trrt_tree_DB.get_all_elements_from_database_as_one_list("disconnectivity_tree/vertex_property")
        print "Number of energies: %d" % len(self.trrt_tree_DB.get_data_values_from_elements_as_float(samples, "critical_point/energy"))
        for sample in samples :
            instance_index = self.trrt_tree_DB.get_data_values_from_elements_as_integer([sample], "critical_point/base/instance_index")[0]
            index = self.trrt_tree_DB.get_data_values_from_elements_as_integer([sample], "index")[0]
            energy = self.trrt_tree_DB.get_data_values_from_elements_as_float([sample], "critical_point/energy")[0]
            critical_points.append([index, energy, self.samples[instance_index]])

        i = 0
        for critical_point in critical_points:
            if critical_point[0] == 0:
                critical_points[i].append(self.db.addMinimum(critical_point[1],np.array( critical_point[2])))
            i = i + 1

        sources = self.trrt_tree_DB.get_all_float_from_database_as_one_list("disconnectivity_tree/u")
        targets = self.trrt_tree_DB.get_all_float_from_database_as_one_list("disconnectivity_tree/v")
        for i in range(len(sources)):
            vertex_1 = int(sources[i])
            vertex_2 = int(targets[i])
            critical_points[vertex_1].append(critical_points[vertex_2][3])
            if len(critical_points[vertex_1]) == 5:
                min_1 = critical_points[vertex_1][3]
                min_2 = critical_points[vertex_1][4]
                if min_1.energy >= critical_points[vertex_1][1] or  min_2.energy >= critical_points[vertex_1][1]:
                    print "%.2f %.2f %.2f" % (min_1.energy, min_2.energy, critical_points[vertex_1][1])
                if min_1 < min_2:
                    self.db.addTransitionState(critical_points[vertex_1][1], np.array(critical_points[vertex_1][2]), min_1, min_2)
                else:
                    self.db.addTransitionState(critical_points[vertex_1][1], np.array(critical_points[vertex_1][2]), min_2, min_1)
                        
    
    def create_disconnectivity_tree_with_pele_from_database(self):
        print "Converting database to graph"
        graph = database2graph(self.db)
        print "Computing the DG"
        if self.options.energy_level == "" :
            dg = DisconnectivityGraph(graph)
        else:
            dg = DisconnectivityGraph(graph, None, 20, float(self.options.energy_level))
        # dg = DisconnectivityGraph(graph)
        dg.calculate()
        dg.plot()
        #plt.show()

        dg_filename = "%s/%s/DG.pdf" %(self.output_dir, self.input_prefix)
        plt.savefig(dg_filename)
    def store_trrt_time(self):

        return self.trrt_tree_DB.get_leftmost_data_values_from_database_as_float("time")[0]
        
    def store_initial_energy(self):
        ehist = options.input_dir + "/stats-trrt/stats_"+ self.input_prefix+".ehist"
        fp = open(ehist , 'r')
        line = fp.readline()
        TRRT_statistics_for_one_run.initial_energies.append(float(line))
        return float(line)

    def run_trrt_sampler(self)   :

        cmd = "%s.exe -f  %s -e %s" % (self.options.application_name, self.options.config_file_name, self.options.extend_mode)
        os.system(cmd)     

    def run_trrt_sampler_with_tomato(self) :

        cmd = "%s.exe -f  %s -e %s -t %s -n nnq_l" % (self.options.application_name, self.options.config_file_name,self.options.extend_mode, self.options.nb_nn)       
        os.system(cmd)   
  
    def run_only_tomato(self) :

        cmd = "%s.exe -L %s -e %s -t %s" % (self.options.application_name, self.options.trrt_file_name,self.options.extend_mode, self.options.nb_nn)       
        os.system(cmd)    
    def run_assessment(self)  :
        if self.options.mode == "assess-no-tomato":
            quenched_mins_filename = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_samples.bin"

        else: 
            quenched_mins_filename = options.input_dir + "/raw-data/" + self.input_prefix + "_quenched_mins.bin"

        print quenched_mins_filename

        wales_filename = "bln_sampler/wales_threshold_m100.txt"
        wales_filename2 = "bln_sampler/wales_10_ss.txt"
      #  wales_filename = "bln_sampler/wales_10_ss.txt"
        cmd = "%s.exe -s %s -w %s -e -100" % (self.options.application_name, quenched_mins_filename , wales_filename)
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
       
        statistics_ar = []
        time = self.store_trrt_time()
        initial_energy = self.store_initial_energy()
        self.store_metropolis_ratios_and_extend_statistics(statistics_ar)
        fp.write("This run has generated :\n")
        fp.write("\\begin{itemize}\n")
        fp.write("\\item initial point of energy:%s\n"% initial_energy)
        fp.write("\\item energy decrease points :%s\n" % statistics_ar[0][0])
        fp.write("\\item energy increase accepted points :%s\n" % statistics_ar[0][1])
        fp.write("\\item energy increase rejected points :%s\n" % statistics_ar[0][2])
        fp.write("\\item energy increase ratio of accepted points :%s\n" % statistics_ar[0][3])

        TRRT_statistics_for_one_run.accept_ratios.append(statistics_ar[0][3])

        fp.write("\\item average of iterations to find a moveset satisfying the neighborhood point:%s\n" % statistics_ar[0][6])

        fp.write("\\end{itemize}\n")
        fp.write("The time spent to generate a samples present in the RR-tree :%s\n" % time)

        if self.options.mode != "trrt" and self.options.mode != "assess-no-tomato" :

            statistics_tomato = []
            self.store_tomato_statistics(statistics_tomato)
            fp.write("When analysing the sampling with Tomato, we obtain:\n")
            fp.write("\\begin{itemize}\n")
            fp.write("\\item nb of connected components in the nng :%s\n" % statistics_tomato[0][0][0])
            fp.write("\\item nb of minima :%s\n" % statistics_tomato[0][1][0])

            TRRT_statistics_for_one_run.nb_mins_tomato.append(statistics_tomato[0][1][0])

            fp.write("\\item nb of saddles :%s\n" % statistics_tomato[0][2][0])
            fp.write("\\end{itemize}\n")

        if (self.options.quench_info):

            if self.options.mode == "assess-no-tomato":
                fp.write("When quenching all samples, we obtain:\n")
                fp.write("\\begin{itemize}\n")
                fp.write("\\item (matched minima, us-wales, wales-us) $E < -100 $: %s " % self.quenched_mins_vs_wales_info[-1])
                fp.write("\\item (matched minima, us-wales, wales-us) wales top structures : %s " % self.quenched_mins_vs_wales_10_ss_info[-1])
                # fp.write("\\item matched minima  with $E < -100$ (energy; distance; energy-wales) : ")
                fp.write("\\item matched minima top ten (energy; distance; energy-wales) : ")

            else:
                fp.write("When quenching the minima obtained by Tomato, we obtain:\n")
                fp.write("\\begin{itemize}\n")
                fp.write("\\item (matched minima, tomato-wales, wales-tomato) $E < -100 $: %s " % self.quenched_mins_vs_wales_info[-1])
                fp.write("\\item (matched minima, tomato-wales, wales-tomato) wales top structures : %s " % self.quenched_mins_vs_wales_10_ss_info[-1])
                # fp.write("\\item matched minima  with $E < -100$ (energy; distance; energy-wales) : ")
                fp.write("\\item matched minima top ten (energy; distance; energy-wales) : ")

            if ( self.options.mode == "run" or self.options.mode == "assess" or self.options.mode == "latex" or self.options.mode == "assess-no-tomato"):
                for line in self.quenched_mins_vs_wales_10_ss_info:
                    fp.write("%s ; " % line)

            else:
                for energy in self.quenched_mins_energies:
                    if energy < -100:
                        fp.write("%s " % energy)
            
            fp.write("\n")
            fp.write("\\end{itemize}\n")


        print hist_file_names
        for file_name in hist_file_names:
            input_file_name = file_name
            fp.write("\\begin{figure}\n\n")
            fp.write("\\begin{center}\\includegraphics[height=6cm]{%s/%s/%s}\\end{center}\n\n" % (self.output_dir,self.input_prefix,input_file_name))
            fp.write("\\caption{%s}\n\n" % re.sub('_', '-', self.input_prefix))
            fp.write("\\end{figure}\n\n")

        if self.options.mode != "trrt" and self.options.mode != "assess-no-tomato":
            tomato_file_names = []
            self.convert_tomato_diagrams_to_pdf(tomato_file_names) 
            for file_name in tomato_file_names:
                input_file_name = file_name
                fp.write("\\begin{figure}\n\n")
                fp.write("\\begin{center}\\includegraphics[height=6cm]{%s/%s/%s}\\end{center}\n\n" %  (self.output_dir,self.input_prefix,input_file_name))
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

        # run trrt_sampler + tomato + assessment

        if self.options.mode == "run":

            self.run_trrt_sampler_with_tomato()
            self.run_assessment()
            hist_file_names = []
            
            # load the trrt file 

            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin")
            self.trrt_tree_DB.load_from_directory(options.input_dir,"raw-data/%s_trrt_sampler.xml"% self.input_prefix)

            # generate histograms/plots

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)
            # generate the tex file
            self.generate_tex(self.input_prefix,hist_file_names)

        # run only the trrt

        if self.options.mode == "trrt":
            self.run_trrt_sampler()
            hist_file_names = []

            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin")
            self.trrt_tree_DB.load_from_directory(options.input_dir,"raw-data/%s_trrt_sampler.xml"% self.input_prefix)

            # generate histograms/plots

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            # generate the tex file

            self.generate_tex(self.input_prefix,hist_file_names)

            # run trrt_sampler + tomato + assessment

            #just tomato assuming trrt has run and the generated files are available

        if self.options.mode == "tomato":
            self.run_tomato()
            hist_file_names = []
            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin",self.samples)

            self.trrt_tree_DB.load_from_directory(options.input_dir,"raw-data/%s_trrt_sampler.xml"% self.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)
            self.generate_tex(self.input_prefix,hist_file_names)

    
            # assessment +  tex, assuming trrt has run and the files generated are available
        if self.options.mode == "assess":
            self.run_assessment()
            hist_file_names = []          
            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin",self.samples)
            print "%s_tree_sampler.xml" % (self.input_prefix)
            self.trrt_tree_DB.load_from_directory(options.input_dir+"/raw-data/","%s_tree_sampler.xml" % self.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_vs_wales_info(hist_file_names)
            self.generate_tex(self.input_prefix,hist_file_names)

        if self.options.mode == "assess-no-tomato":
            #self.run_assessment()
            hist_file_names = []          
            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin",self.samples)
            print "%s_tree_sampler.xml" % (self.input_prefix)
            self.trrt_tree_DB.load_from_directory(options.input_dir+"/raw-data/","%s_tree_sampler.xml" % self.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_vs_wales_info(hist_file_names)
            self.generate_tex(self.input_prefix,hist_file_names)

             # assessment assuming trrt&co has run and the files generated are available
        if self.options.mode == "latex":
            hist_file_names = []          
            self.load_samples_from_binary(options.input_dir + "/raw-data/" + self.input_prefix + "_samples.bin",self.samples)
            print "%s_tree_sampler.xml" % (self.input_prefix)
            self.trrt_tree_DB.load_from_directory(options.input_dir+"/raw-data/","%s_tree_sampler.xml" % self.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_vs_wales_info(hist_file_names)
            self.generate_tex(self.input_prefix,hist_file_names)

 #i################################################################################

class TRRT_statistics:

    def __init__(self, options):

        self.options = options
        self.output_dir = "%s/projects/proj-research/andrea-papers/tex/critical-points-sampling/bln69-results" % self.getenv("HOME")

    def getenv(self, name):
        if not(name in os.environ.keys()):
            sys.exit("%s is not defined !" % name)
        else:
            return os.environ.get(name)
    def dump_all_runs_table_pack(self, fp):
        
        t = Table.Table(7, justs='lrclrcl', caption='Summary of results all runs', label="tab:label")
        t.add_header_row(['run', '$E_{0}$', 'accept ratio', '# $mins_{tomato}$', '# $mins_{quenched}$ ', '# matched mins E < -100', '# matched mins 10 ss'])
        data = [] 
        data.append(TRRT_statistics_for_one_run.model_names)
        data.append(TRRT_statistics_for_one_run.initial_energies)
        data.append(TRRT_statistics_for_one_run.accept_ratios)
        data.append(TRRT_statistics_for_one_run.nb_mins_tomato)
        data.append(TRRT_statistics_for_one_run.nb_quenched_mins_tomato)
        data.append(TRRT_statistics_for_one_run.nb_common_mins)
        data.append(TRRT_statistics_for_one_run.nb_common_mins_10_ss)
        for i in range(len(data)):
            print len(data[i])
      # t.add_data(data, sigfigs=2)
       # t.print_table(fp)

    def dump_all_runs_table(self, fp):
        if options.mode == "assess" or options.mode == "latex":
            print "dumping the table"
            fp.write("\\begin{tabular}{|l|l|l|l|l|l|l|}\n\n")
            fp.write("\hline\n")
            fp.write("$E_{0}$ & $E_{med}$ accept ratio & $mins_t$ & $mins_q$ & $mins_m E < -100$ & $mins_m$ 10 \\\\\n")
            for i in range(len(TRRT_statistics_for_one_run.model_names)):
                fp.write("\hline\n")
                fp.write("\\multicolumn{7}{|c|}{%s} \\\\\n" % self.convert_model_name_to_latex_string(TRRT_statistics_for_one_run.model_names[i]))
                fp.write("\hline\n")
                # print TRRT_statistics_for_one_run.model_names[i], TRRT_statistics_for_one_run.initial_energies[i], TRRT_statistics_for_one_run.accept_ratios[i], TRRT_statistics_for_one_run.nb_mins_tomato[i], TRRT_statistics_for_one_run.nb_quenched_mins_tomato[i], TRRT_statistics_for_one_run.nb_common_mins[i], TRRT_statistics_for_one_run.nb_common_mins_10_ss[i]
                fp.write("%.2f & %.2f & %.2f & %s & %s & %s & %s\\\\\n" % (TRRT_statistics_for_one_run.initial_energies[i], TRRT_statistics_for_one_run.energy_medians[i], TRRT_statistics_for_one_run.accept_ratios[i], TRRT_statistics_for_one_run.nb_mins_tomato[i], TRRT_statistics_for_one_run.nb_quenched_mins[i], TRRT_statistics_for_one_run.nb_common_mins[i], TRRT_statistics_for_one_run.nb_common_mins_10_ss[i]))
                fp.write("\hline\n")
                fp.write("\\end{tabular}\n")
        if options.mode == "assess-no-tomato":
            print "dumping the table"
            fp.write("\\begin{tabular}{|l|l|l|l|l|l|}\n\n")
            fp.write("\hline\n")
            fp.write("$E_{0}$ & $E_{med}$ accept ratio & $mins_q$ & $mins_m E < -100$ & $mins_m$ 10 \\\\\n")
            print len(TRRT_statistics_for_one_run.model_names)
            print len(TRRT_statistics_for_one_run.initial_energies)
            print len(TRRT_statistics_for_one_run.accept_ratios)
            print len(TRRT_statistics_for_one_run.nb_quenched_mins),
            print len(TRRT_statistics_for_one_run.nb_common_mins)
            print len(TRRT_statistics_for_one_run.nb_common_mins_10_ss)
            for i in range(len(TRRT_statistics_for_one_run.model_names)):
                fp.write("\hline\n")
                fp.write("\\multicolumn{6}{|c|}{%s} \\\\\n" % self.convert_model_name_to_latex_string(TRRT_statistics_for_one_run.model_names[i]))
                fp.write("\hline\n")
                print TRRT_statistics_for_one_run.model_names[i], TRRT_statistics_for_one_run.initial_energies[i], TRRT_statistics_for_one_run.accept_ratios[i], TRRT_statistics_for_one_run.nb_quenched_mins[i], TRRT_statistics_for_one_run.nb_common_mins[i], TRRT_statistics_for_one_run.nb_common_mins_10_ss[i]
                fp.write("%.2f & %.2f & %.2f & %s & %s & %s\\\\\n" % (TRRT_statistics_for_one_run.initial_energies[i], TRRT_statistics_for_one_run.energy_medians[i], TRRT_statistics_for_one_run.accept_ratios[i], TRRT_statistics_for_one_run.nb_quenched_mins[i], TRRT_statistics_for_one_run.nb_common_mins[i], TRRT_statistics_for_one_run.nb_common_mins_10_ss[i]))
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
        #fp.write("\\input{../deluxetable.sty}\n\n")

        fp.write("\\begin{document}\n\n")
        fp.write("\\tableofcontents\n\n")


        for model in TRRT_statistics_for_one_run.model_names: 
            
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
                            
            stats_for_one_run = TRRT_statistics_for_one_run(options)
            stats_for_one_run.run()

        if (options.input_Dir is not None):
            
            self.model_names = glob.glob("%s/bln69*" % options.input_Dir)
            print "I'm going to run the statistics for %s director(y)ies" % len(self.model_names)
            for model in self.model_names: 
                self.options.input_dir = model
                print model
                stats_for_one_run = TRRT_statistics_for_one_run(self.options)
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
parser.add_option("-m", "--mode", dest="mode", help="Run mode: (1) run trrt-sampler (2)run trrt-sampler and tomato on the generated samples (3) generate the probes for the coverage assessment (4) run the assessment (5) generate the tex for ")

# information added from the previous line: 
# xfc: remove since we have it from the individual options run  / tomato  / assessment / latex
parser.add_option("-a", "--application-name", dest="application_name", help="The name of the application to launch: trrt-sampler-BLN.exe, trrt-sampler-BLN-tree.exe,etc")

# options for Tomato
# xfc: plug option --tomato
parser.add_option("-n", "--nb-neighbours-tomato",dest="nb_nn",default=4, help="NB of neighbours for tomato, default 4")

# options for TRRT
# xfc: plug option for trrt run
parser.add_option("-c", "--config-file-name", dest="config_file_name", help="Config file name for run sampler")
parser.add_option("-e", "--extend-mode", dest="extend_mode",default = "a", help="Extend mode for trrt sampler")
parser.add_option("-t", "--trrt-file-name", dest="trrt_file_name", help="Load a trrt sampler xml file and run tomato")

# options for assessment
parser.add_option("-E", "--energy-level", dest="energy_level",default = "", help="Energy level for the sqlite database")
parser.add_option("-q", "--quenching-info", dest="quench_info",action="store_true",default=False, help="Analyse the information obtained from quenching")


## Main
#i################################################################################
(options, args) = parser.parse_args()

stats = TRRT_statistics(options)
stats.run()

