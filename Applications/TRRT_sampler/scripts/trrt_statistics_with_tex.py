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

class TRRT_statistics:

    def __init__(self, options):

        self.options = options

        if options.input_prefix:
            self.input_prefix = options.input_prefix
        else:
            self.input_prefix = options.input_directory


        if not options.input_directory:
            print "You should provide an input directory"
            exit(1)
        self.trrt_tree_DB = PALSE_xml_DB()

        self.quenched_mins_DB = PALSE_xml_DB()

        self.samples = {}
        self.quenched_mins = {}
        self.quenched_mins_energies = []
        self.quenched_mins_vs_wales_info = []

       # self.load_samples_from_binary(options.input_directory + "/" + options.input_prefix + "_samples.bin")

        self.db = Database(db = "%s.sqlite" % options.input_prefix)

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

        quenched_mins_filename = options.input_directory + "/raw-data/" + options.input_prefix + "_quenched_mins.bin"

        print quenched_mins_filename
        self.load_samples_from_binary(quenched_mins_filename, self.quenched_mins)
        self.quenched_mins_DB.load_from_directory(options.input_directory+"/raw-data/" ,"%s_quenched_mins.xml" % options.input_prefix)
        print options.input_directory + "/raw-data/" + options.input_prefix + "_quenched_mins.xml"

        self.quenched_mins_energies = self.quenched_mins_DB.get_all_float_from_database_as_one_list("quenched_mins/item/first")
        PALSE_statistic_handle.Rhist2d(self.quenched_mins_energies, "%s/%s/quenched_mins_energy_profile.eps"  % (self.output_dir,self.input_prefix),"Quenched_minima_energies", 24)
        os.system("ps2pdf -dEPSCrop %s/%s/quenched_mins_energy_profile.eps %s/%s/quenched_mins_energy_profile.pdf" % (self.output_dir, self.options.input_prefix,self.output_dir, self.options.input_prefix))
        file_names.append("quenched_mins_energy_profile")

      #  samples = self.quenched_mins_DB.get_all_elements_from_database_as_one_list("quenched_mins/item")
       # for sample in samples :
          #  instance_index = self.trrt_tree_DB.get_data_values_from_elements_as_integer([sample], "critical_point/base/instance_index")[0]
          #  instance_index = self.trrt_tree_DB.get_data_values_from_elements_as_integer([sample], "second")[0]
          #  energy = self.get_all_float_from_database_as_one_listtrrt_tree_DB.get_data_values_from_elements_as_float([sample], "first")
          #  energies.append(energy)
          #  critical_points.append([index, energy, self.quenched_mins[instance_index]])
        
    def store_quenching_vs_wales_info(self, file_names):

        comp_quenched_mins_filename = options.input_directory + "/tomato/" + options.input_prefix + "quenched_mins_vs_wales.txt"
        self.load_samples_from_binary(self, quenched_mins_filename, quenched_mins)
        self.quenched_mins_DB.load_from_directory(self.input_directory ,"raw-data/%s_quenched_mins.xml" % self.input_prefix)

        self.quenched_mins_energies = self.quenched_mins_DB.get_all_float_from_database_as_one_list("quenched_mins/item/first")

        PALSE_statistic_handle.Rhist2d(energies, "%s/%s/quenched_energy_hist.eps"  % (self.output_dir,self.input_prefix),"Quenched minima energies", 24)
        os.system("ps2pdf -dEPSCrop %s/%s/quenched_energy_hist.eps" % (self.output_dir, self.options.input_prefix))
        file_names.append("quenched_energy_hist")
        #store the comparison info
        fp = open(comp_quenched_mins_filename, "r" )
        for line in fp:
            self.quenched_mins_vs_wales_info.append(line)
        fp.close()
        
        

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
#        PALSE_statistic_handle.Rhist2d(log_energies, "log_energy_profile.eps", "LogEnergyProfile")

        os.system("ps2pdf -dEPSCrop %s/%s/energy_profile.eps %s/%s/energy_profile.pdf" % (self.output_dir, self.options.input_prefix,self.output_dir, self.options.input_prefix))
        file_names.append("energy_profile")
#        os.system("epstopdf log_energy_profile.eps")


    def create_delta_energy_vs_lrmsd_graph(self, file_names):

        lrmsds = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree_sampler/tree/edge_property/compare_distance")
        delta_energies = self.trrt_tree_DB.get_all_float_from_database_as_one_list("tree_sampler/tree/edge_property/delta_energy")
 #       log_delta_energies = []
 #       for e in delta_energies:
 #           log_delta_energies.append(math.log(e))
        PALSE_statistic_handle.Rplot2d(lrmsds, delta_energies, "%s/%s/lrmsd_vs_delta_energy.eps" %(self.output_dir, self.options.input_prefix), "LRMSD", "DeltaEnergy", 24)
 #       PALSE_statistic_handle.Rplot2d(lrmsds, log_delta_energies, "lrmsd_vs_log_delta_energy.eps", "LRMSD", "LogDeltaEnergy")

        os.system("ps2pdf -dEPSCrop %s/%s/lrmsd_vs_delta_energy.eps %s/%s/lrmsd_vs_delta_energy.pdf" % (self.output_dir, self.options.input_prefix,self.output_dir, self.options.input_prefix))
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
        os.system("ps2pdf -dEPSCrop %s/stats-tomato/tomato_%s_PD.eps %s/%s/PD.pdf" % (self.options.input_prefix,self.options.input_prefix,self.output_dir,self.options.input_prefix))

     #   self.create_database_of_minima_and_transition_states()
        #self.create_disconnectivity_tree_with_pele_from_database()
        #os.system("ps2pdf -dEPSCrop %s/%s/DG.eps" %self.options.input_prefix)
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

        dg_filename = "%s/%s/DG.pdf" %(self.output_dir, self.options.input_prefix)
        plt.savefig(dg_filename)
    def store_trrt_time(self):

        return self.trrt_tree_DB.get_leftmost_data_values_from_database_as_float("time")[0]


    def step_1_run_trrt_sampler(self)   :

        cmd = "%s.exe -f  %s -e %s" % (self.options.application_name, self.options.config_file_name, self.options.extend_mode)
        os.system(cmd)     
        exit(0)
    def step_2_run_trrt_sampler_with_tomato(self) :

        cmd = "%s.exe -f  %s -e %s -t %s -n nnq_l" % (self.options.application_name, self.options.config_file_name,self.options.extend_mode, self.options.nb_nn)       
        os.system(cmd)     
    def step_2_bis_run_tomato(self) :

        cmd = "%s.exe -L %s -e %s -t %s" % (self.options.application_name, self.options.trrt_file_name,self.options.extend_mode, self.options.nb_nn)       
        os.system(cmd)    
    def step_4_run_assessment(self)  :
        quenched_mins_filename = options.input_directory + "/raw-data/" + options.input_prefix + "_quenched_mins.bin"
        wales_filename = "wales_refland.enl"
        cmd = "%s.exe -s %s -w %s" % (self.options.application_name, quenched_mins_filename , wales_filename)       





         
        
    def step_5_latex_wrapper(self):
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


    def step_5_latex_main(self,hist_file_names):

        fp = open(self.latex_main_fn, 'w')
       
        statistics_ar = []
        time = self.store_trrt_time()
        self.store_metropolis_ratios_and_extend_statistics(statistics_ar)
        fp.write("This run has generated :\n")
        fp.write("\\begin{itemize}\n")
        fp.write("\\item energy decrease points :%s\n" % statistics_ar[0][0])
        fp.write("\\item energy increase accepted points :%s\n" % statistics_ar[0][1])
        fp.write("\\item energy increase rejected points :%s\n" % statistics_ar[0][2])
        fp.write("\\item energy increase ratio of accepted points :%s\n" % statistics_ar[0][3])
        fp.write("\\item average of iterations to find a moveset satisfying the neighborhood point:%s\n" % statistics_ar[0][6])

        fp.write("\\end{itemize}\n")
        fp.write("The average time spent to generate a sample present in the RR-tree :%s\n" % time)

        if self.options.mode == "1" or self.options.mode == "6" or self.options.mode == "4" or  self.options.mode == "5":
            statistics_tomato = []
            self.store_tomato_statistics(statistics_tomato)
            fp.write("When analysing the sampling with Tomato, we obtain:\n")
            fp.write("\\begin{itemize}\n")
            fp.write("\\item nb of connected components in the nng :%s\n" % statistics_tomato[0][0])
            fp.write("\\item nb of minima :%s\n" % statistics_tomato[0][1])
            fp.write("\\item nb of saddles :%s\n" % statistics_tomato[0][2])
            fp.write("\\end{itemize}\n")

        if (self.options.quench_info):
            fp.write("When quenching the minima obtained by Tomato, we obtain:\n")
            fp.write("\\begin{itemize}\n")
            fp.write("\\item nb of distinct quench minima: %s" % len(self.quenched_mins_energies))
            fp.write("\\item energies of lowest minimas: ")
            if ( self.options.mode == "4"):
                for line in self.quenched_mins_vs_wales_info:
                    fp.write("%s ;" % line)

            else:
                for energy in self.quenched_mins_energies:
                    if energy < -90:
                        fp.write("%s " % energy)
            
            fp.write("\n")
            fp.write("\\end{itemize}\n")


        print hist_file_names
        for file_name in hist_file_names:
            input_file_name = file_name
            fp.write("\\begin{figure}\n\n")
            fp.write("\\begin{center}\\includegraphics[height=6cm]{%s}\\end{center}\n\n" % input_file_name)
            fp.write("\\caption{%s}\n\n" % re.sub('_', '-', self.input_prefix))
            fp.write("\\end{figure}\n\n")

        if self.options.mode == "1" or self.options.mode == "6" or self.options.mode == "4" or  self.options.mode == "5":
            tomato_file_names = []
            self.convert_tomato_diagrams_to_pdf(tomato_file_names) 
            for file_name in tomato_file_names:
                input_file_name = file_name
                fp.write("\\begin{figure}\n\n")
                fp.write("\\begin{center}\\includegraphics[height=6cm]{%s}\\end{center}\n\n" % input_file_name)
                fp.write("\\caption{%s}\n\n" % re.sub('_', '-', self.input_prefix))
                fp.write("\\end{figure}\n\n")    
        fp.close()

       
    def step_5_generate_tex(self, input_prefix, hist_file_names):
        
        # fn: filename; fp: file pointer
        self.latex_wrapper_fn= "%s/%s/report.tex" % (self.output_dir,self.input_prefix)
        self.latex_main_fn = "%s/%s/report-main.tex" % (self.output_dir,self.input_prefix)
        self.step_5_latex_main(hist_file_names)
        self.step_5_latex_wrapper()
        

    def run(self):

        os.system("mkdir %s/%s" % (self.output_dir,self.input_prefix))
            #trrt_sampler+tex

        if int (self.options.mode) == 0:
            self.step_1_run_trrt_sampler()
            hist_file_names = []
            self.load_samples_from_binary(options.input_directory + "/raw-data/" + options.input_prefix + "_samples.bin")

            self.trrt_tree_DB.load_from_directory(options.input_directory,"raw-data/%s_trrt_sampler.xml"% options.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            self.step_5_generate_tex(self.options.input_prefix,hist_file_names)

            #trrt_sampler+ tomato+tex

        if int (self.options.mode) == 1:
            self.step_2_run_trrt_sampler_with_tomato()
            hist_file_names = []

            self.trrt_tree_DB.load_from_directory(options.input_directory,"raw-data/%s_trrt_sampler.xml"% options.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)

            self.step_5_generate_tex(self.options.input_prefix,hist_file_names)

            #just tomato assuming trrt has brun and the generated files are available +tex file generation

        if int (self.options.mode) == 2:
            self.step_2_bis_run_tomato()
            hist_file_names = []
            self.load_samples_from_binary(options.input_directory + "/raw-data/" + options.input_prefix + "_samples.bin",self.samples)

            self.trrt_tree_DB.load_from_directory(options.input_directory,"raw-data/%s_trrt_sampler.xml"% options.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)
            self.step_5_generate_tex(self.options.input_prefix,hist_file_names)

            #trrt_sampler+ tomato+ assessment(local energy profiles) +tex file
        if int (self.options.mode) == 3:
            self.step_2_run_trrt_sampler_with_tomato()
            self.step_4_run_assessment()
            hist_file_names = []
            self.load_samples_from_binary(options.input_directory + "/raw-data/" + options.input_prefix + "_samples.bin", self.samples)

            self.trrt_tree_DB.load_from_directory(options.input_directory,"raw-data/%s_trrt_sampler.xml"% options.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)
            self.step_5_generate_tex(self.options.input_prefix,hist_file_names)

            #assessment +  tex, assuming trrt has run and the files generated are available
        if int (self.options.mode) == 4:
            hist_file_names = []          
            self.load_samples_from_binary(options.input_directory + "/raw-data/" + options.input_prefix + "_samples.bin",self.samples)
            print "%s_tree_sampler.xml" % (options.input_prefix)
            self.trrt_tree_DB.load_from_directory(options.input_directory,"raw-data/%s_tree_sampler.xml" % options.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)
            self.step_5_generate_tex(self.options.input_prefix,hist_file_names)

            #just tex, assuming trrt has run and the files generated are available

        if int (self.options.mode) == 5:
            hist_file_names = []          
            self.load_samples_from_binary(options.input_directory + "/raw-data/" + options.input_prefix + "_samples.bin",self.samples)
            print "%s/raw-data/%s_tree_sampler.xml" % (options.input_directory,options.input_prefix)
            self.trrt_tree_DB.load_from_directory(options.input_directory+"/raw-data/","%s_tree_sampler.xml" % options.input_prefix)

            self.create_energy_profile(hist_file_names)
            self.create_delta_energy_vs_lrmsd_graph(hist_file_names)
            if (self.options.quench_info):
                self.store_quenching_info(hist_file_names)
            self.step_5_generate_tex(self.options.input_prefix,hist_file_names)
 
            #loads the database previously generated of mins and transitions and plots the DG
        if int (self.options.mode) == 6:
            
            self.create_disconnectivity_tree_with_pele_from_database()

            


## parsing the command line
 #i################################################################################


parser = OptionParser()
parser.add_option("-d", "--directory", dest="input_directory", help="Input directory containing the xml files")
parser.add_option("-f", "--file-pattern", dest="file_pattern", default=".*_tree_sampler.xml", help="File pattern for th trrt tree xml files")
parser.add_option("-m", "--mode", dest="mode", help="Run mode: (1) run trrt-sampler (2)run trrt-sampler and tomato on the generated samples (3) generate the probes for the coverage assessment (4) run the assessment (5) generate the tex for ")
parser.add_option("-l", "--latex-full-file", dest="full_file", action='store_true', help="Writes a tex file with the preamble")
parser.add_option("-i", "--input-prefix", dest="input_prefix", help=".")
parser.add_option("-a", "--application-name", dest="application_name", help="The name of the application to launch: trrt-sampler-BLN.exe, trrt-sampler-BLN-tree.exe,etc")
parser.add_option("-n", "--nb-neighbours-tomato",dest="nb_nn",default=4, help="NB of neighbours for tomato, default 4")
parser.add_option("-c", "--config-file-name", dest="config_file_name", help="Config file name for run sampler")
parser.add_option("-e", "--extend-mode", dest="extend_mode",default = "a", help="Extend mode for trrt sampler")
parser.add_option("-E", "--energy-level", dest="energy_level",default = "", help="Energy level for the sqlite database")
parser.add_option("-t", "--trrt-file-name", dest="trrt_file_name", help="Load a trrt sampler xml file and run tomato")
parser.add_option("-q", "--quenching-info", dest="quench_info",action="store_true",default=False, help="Analyse the information obtained from quenching")
## Main
#i################################################################################
(options, args) = parser.parse_args()

stats = TRRT_statistics(options)
stats.run()

