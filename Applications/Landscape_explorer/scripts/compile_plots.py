#! /usr/bin/python

import os
import pdb
import sys
import re
from optparse import OptionParser
import numpy as np

import rpy2.robjects as robjects


## Parser
#i################################################################################
class Box_plotter_for_landscape_explorers:

    #color_map = {'trrt' : 'lightgreen', 'bh' : 'lightblue', 'hybrid' :'darkblue', 'trrt-moveset': 'darkgreen', 'stratified' : 'red'}
    model_names = []
    output_fnames = []
    data = {}
    plotted_variable_names = []

    def __init__(self, options):

        self.options = options
        Box_plotter_for_landscape_explorers.model_names =  options.model_names.split(";")

        Box_plotter_for_landscape_explorers.plotted_variable_names = ["time", "nb_minima", "minima_nb_found_minima", "minima_found_minima_overall", "minima_bbox_medians", "minima_diameters", "minima_bbox_volumes", "minima_mean_rmsf", "minima_mean_energy", "minima_median_energy", "minima_nb_unfound_minima"]
        
        Box_plotter_for_landscape_explorers.variable_names_dict = {"time":"Run time", "nb_minima": "Num. minima", "minima_nb_found_minima" : "Num. minima",  "minima_found_minima_overall" : "Num. minima", "minima_bbox_medians": "BBox side: median length", "minima_diameters": "BBox: diameter", "minima_bbox_volumes" : "BBox: volume", "minima_mean_rmsf": "Mean RMSF", "minima_mean_energy": "Mean energy", "minima_median_energy": "Median energy", "minima_nb_unfound_minima": "Num. novel minima"}
        
        #Box_plotter_for_landscape_explorers.plotted_variable_names = ["time", "nb_minima", "minima_nb_found_minima", "minima_bbox_medians", "minima_diameters","minima_bbox_volumes", "minima_mean_rmsf", "minima_mean_energy", "minima_median_energy", "quenched_time", "nn_time", "time_without_nn_quench"]

    def Rboxplot(self, start_index, plotted_variable_name):

        model_names = []
        for name in Box_plotter_for_landscape_explorers.model_names:
            
            model_names.append(name.replace('-', '_'))
      
        rcommand = "library(ggplot2)"
        robjects.r(rcommand)

        plot_name = "%s_%s_%d" % (self.options.prefix, plotted_variable_name, start_index)  
        Box_plotter_for_landscape_explorers.output_fnames.append(plot_name)
        rcommand = "pdf(\""+plot_name+".pdf\")"
        robjects.r(rcommand)
        robjects.r("par(pdf=%d)" % 16)

        x_R = robjects.StrVector(model_names)
        robjects.globalenv["model_names"] = x_R

        r_name_concatenated = "%s_%d" % (plotted_variable_name, start_index)
        robjects.globalenv[r_name_concatenated] = robjects.FloatVector([])    

       # rcommand0 = "data_r <- data.frame("
        all_plotted_variable_values = []
        all_model_names_rep =[]
        #i = 0
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            if plotted_variable_name in Box_plotter_for_landscape_explorers.data[model_name][start_index].keys():
                #i += 1
                x = [model_name]
                nb_times = len(Box_plotter_for_landscape_explorers.data[model_name][start_index][plotted_variable_name])
                #repeated_x = [i] * nb_times
                #all_model_names_rep.extend(repeated_x)
                repeated_x = x * nb_times
                all_model_names_rep.extend(repeated_x)
                all_plotted_variable_values.extend(Box_plotter_for_landscape_explorers.data[model_name][start_index][plotted_variable_name])
            
        i = 0
        x_R = robjects.StrVector(all_model_names_rep)
        #x_R = robjects.FloatVector(all_model_names_rep)
        var_name_x = "algo_vec"
        var_name_y = "%s_%s" % (plotted_variable_name, start_index)
        robjects.globalenv[var_name_x] = x_R
        y_R = robjects.FloatVector(all_plotted_variable_values)
        robjects.globalenv[var_name_y] = y_R
        rcommand0  =  "data_r<- data.frame(Algo = %s , %s = %s)\n" % (var_name_x, plotted_variable_name, var_name_y)
        
        """
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            i += 1
            while len(Box_plotter_for_landscape_explorers.data[model_name][start_index][plotted_variable_name]) < 10:
                Box_plotter_for_landscape_explorers.data[model_name][start_index][plotted_variable_name].append("NA")
            y_R = robjects.Vector(Box_plotter_for_landscape_explorers.data[model_name][start_index][plotted_variable_name])
            robjects.globalenv["%s_%s_%d" % (plotted_variable_name, model_name.replace('-', '_'), start_index)] = y_R
            rcommand0 += "Model= c(%s_%s_%d)" % (plotted_variable_name, model_name.replace('-', '_'), start_index)
            if i < len(Box_plotter_for_landscape_explorers.model_names):
                rcommand0 += ", "   
        rcommand0 += ")"    
        """  
        

        
        #print rcommand0
        print(robjects.r(rcommand0))
        rcommand1 = "p1 <- ggplot(data = data_r, aes(x = factor(Algo) , y = %s))" % (plotted_variable_name)
        rcommand1 += " + geom_boxplot(aes(fill=Algo))"

        rcommand1 += " + guides(fill=FALSE)"
        rstrcomm = " + theme(text = element_text(size=20), axis.text.y = element_text(size = 20),axis.title.x = element_blank(),legend.position=\"none\")" 
        #print rstrcomm
        rcommand1 += rstrcomm
        rcommand1 += " + ylab(\"%s\")"% Box_plotter_for_landscape_explorers.variable_names_dict[plotted_variable_name]

        #rcommand1 += "bp + guides(fill=FALSE)"

        rcommand1 += " + geom_point(aes(color = Algo))"
        rcommand1 += " + scale_colour_manual(labels = c("
        i = 0
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            i += 1
            rcommand1 += "\"" + model_name + "\""
            if i < len(Box_plotter_for_landscape_explorers.model_names):
                rcommand1 += ", "
        rcommand1  += "), values = c("
        i = 0
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            if i == 0:
                rcommand1 += "\"#E69F00\""
            elif i == 1:
                rcommand1 += "\"#56B4E9\""
            elif i == 2:
                rcommand1 += "\"#009E73\""
            elif i == 3:
                rcommand1 += "\"#F0E442\""
            elif i == 4:
                rcommand1 += "\"#B3B3B3\""
            elif i == 5:
                rcommand1 += "\"#0072B2\""
            elif i == 6:
                rcommand1 += "\"#E5C494\"" 
            
            i += 1
            if i < len(Box_plotter_for_landscape_explorers.model_names):
                rcommand1 += ", "
        rcommand1 += "))"
        #print rcommand1
        #print(robjects.r(rcommand1))

        rcommand1 += " + scale_fill_manual(labels = c("
        i = 0
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            i += 1
            rcommand1 += "\"" + model_name + "\""
            if i < len(Box_plotter_for_landscape_explorers.model_names):
                rcommand1 += ", "
        rcommand1 += "), values = c("
        i = 0
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            if i == 0:
                rcommand1 += "\"#E69F00\""
            elif i == 1:
                rcommand1 += "\"#56B4E9\""
            elif i == 2:
                rcommand1 += "\"#009E73\""
            elif i == 3:
                rcommand1 += "\"#F0E442\""
            elif i == 4:
                rcommand1 += "\"#0072B2\""
            elif i == 5:
                rcommand1 += "\"#B3B3B3\""
            elif i == 6:
                rcommand1 += "\"#E5C494\""
                                
            i += 1
            if i < len(Box_plotter_for_landscape_explorers.model_names):
                rcommand1 += ", "
        rcommand1  += "))"

        rcommand1 += " + xlim("
        i = 0
        for model_name in Box_plotter_for_landscape_explorers.model_names:
            if i > 0:
                rcommand1 += ", "
            i += 1
            rcommand1 += "\"" + model_name + "\"" 
        rcommand1 += ")"

        print rcommand1
        print(robjects.r(rcommand1))
        robjects.r("dev.off()")

    def parse_file(self, model):

        data_model = {}

        filename = "%s-overall-stats.txt" % model
        fp = open(filename, "r")

        current_start = None
        for line in fp:

            rem_current_start = re.search(r"^start\s(\d+)", line)
            if rem_current_start:
                current_start = int(rem_current_start.group(1))
                data_model[current_start] = {}

            rem_nb_finished_jobs = re.search(r"^nb_finished_jobs\s(\d+)", line)
            if rem_nb_finished_jobs:
                data_model[current_start]["nb_finished_jobs"] = int(rem_nb_finished_jobs.group(1))

            rem_nb_total_jobs = re.search(r"^nb_total_jobs\s(\d+)", line)
            if rem_nb_total_jobs:
                data_model[current_start]["nb_total_jobs"] = int(rem_nb_total_jobs.group(1))

            rem_time = re.search(r"^time\s(.*)", line)
            if rem_time:
                times = rem_time.group(1).split()
                if len(times) > 0:
                    data_model[current_start]["time"] = []
                    for t in times:
                        data_model[current_start]["time"].append(float(t))

            rem_nb_minima = re.search(r"^nb_minima\s(.*)", line)
            if rem_nb_minima:
                nb_minimas = rem_nb_minima.group(1).split()
                if len(nb_minimas) > 0:
                    data_model[current_start]["nb_minima"] = []
                    for t in nb_minimas:
                        data_model[current_start]["nb_minima"].append(int(t))

            rem_minima_nb_found_minima = re.search(r"^minima_nb_found_minima\s(.*)", line)
            if rem_minima_nb_found_minima:
                minima_nb_found_minimas = rem_minima_nb_found_minima.group(1).split()
                data_model[current_start]["minima_nb_found_minima"] = []
                for t in minima_nb_found_minimas:
                    data_model[current_start]["minima_nb_found_minima"].append(int(t))
                    
            rem_minima_nb_unfound_minima = re.search(r"^minima_nb_unfound_minima\s(.*)", line)
            if rem_minima_nb_unfound_minima:
                minima_nb_unfound_minimas = rem_minima_nb_unfound_minima.group(1).split()
                data_model[current_start]["minima_nb_unfound_minima"] = []
                for t in minima_nb_unfound_minimas:
                    data_model[current_start]["minima_nb_unfound_minima"].append(int(t))

            rem_minima_found_minima_overall = re.search(r"^minima_found_minima_overall\s(.*)", line)
            if rem_minima_found_minima_overall:
                minima_found_minima_overalls = rem_minima_found_minima_overall.group(1).split()
                data_model[current_start]["minima_found_minima_overall"] = []
                for t in minima_found_minima_overalls:
                    data_model[current_start]["minima_found_minima_overall"].append(int(t))

            rem_minima_bbox_medians = re.search(r"^minima_bbox_medians\s(.*)", line)
            if rem_minima_bbox_medians:
                minima_bbox_medianss = rem_minima_bbox_medians.group(1).split()
                data_model[current_start]["minima_bbox_medians"] = []
                for t in minima_bbox_medianss:
                    data_model[current_start]["minima_bbox_medians"].append(float(t))

            rem_minima_diameters = re.search(r"^minima_diameters\s(.*)", line)
            if rem_minima_diameters:
                minima_diameterss = rem_minima_diameters.group(1).split()
                data_model[current_start]["minima_diameters"] = []
                for t in minima_diameterss:
                     data_model[current_start]["minima_diameters"].append(float(t))
         
            rem_minima_volumes = re.search(r"^minima_bbox_volumes\s(.*)", line)
            if rem_minima_volumes:
                minima_volumess = rem_minima_volumes.group(1).split()
                data_model[current_start]["minima_bbox_volumes"] = []
                for t in minima_volumess:
                    data_model[current_start]["minima_bbox_volumes"].append(float(t))    

            rem_minima_mean_rmsf = re.search(r"^minima_mean_rmsf\s(.*)", line)
            if rem_minima_mean_rmsf:
                minima_mean_rmsfs = rem_minima_mean_rmsf.group(1).split()
                data_model[current_start]["minima_mean_rmsf"] = []
                for t in minima_mean_rmsfs:
                    data_model[current_start]["minima_mean_rmsf"].append(float(t))

            rem_minima_mean_energy = re.search(r"^minima_mean_energy\s(.*)", line)
            if rem_minima_mean_energy:
                minima_mean_energys = rem_minima_mean_energy.group(1).split()
                data_model[current_start]["minima_mean_energy"] = []
                for t in minima_mean_energys:
                    data_model[current_start]["minima_mean_energy"].append(float(t))

            rem_minima_median_energy = re.search(r"^minima_median_energy\s(.*)", line)
            if rem_minima_median_energy:
                minima_median_energys = rem_minima_median_energy.group(1).split()
                data_model[current_start]["minima_median_energy"] = []
                for t in minima_median_energys:
                    data_model[current_start]["minima_median_energy"].append(float(t))

            rem_quenched_time = re.search(r"^quenched_time\s(.*)", line)
            if rem_quenched_time:
                quenched_times = rem_quenched_time.group(1).split()
                data_model[current_start]["quenched_time"] = []
                for t in quenched_times:
                    data_model[current_start]["quenched_time"].append(float(t))

            rem_nn_time = re.search(r"^nn_time\s(.*)", line)
            if rem_nn_time:
                nn_times = rem_nn_time.group(1).split()
                data_model[current_start]["nn_time"] = []
                for t in nn_times:
                    data_model[current_start]["nn_time"].append(float(t))
                    
        #data_model[current_start]["time_without_nn_quench"] = []
        #for i in range(len(data_model[current_start]["time"])):
        #    if "nn_time" in data_model[current_start].keys():
        #        data_model[current_start]["time_without_nn_quench"].append(data_model[current_start]["time"][i] - data_model[current_start]["quenched_time"][i] - data_model[current_start]["nn_time"][i])
        #    else:
        #        data_model[current_start]["time_without_nn_quench"].append(data_model[current_start]["time"][i] - data_model[current_start]["quenched_time"][i])

                    


        fp.close()
        return data_model
    
    def generate_tex(self, file_names): 
        fp = open("%s" % (self.options.tex),'w')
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


        i = 0
        open_figure = False
        for file_name in file_names:
            input_file_name = file_name
            if i % 4 == 0:
                caption = "\\caption{{\\bf Top Left}: %s, " % re.sub('_', '-', input_file_name)
                open_figure = True
                fp.write("\\begin{figure}[H]\n\n")
                fp.write("\\centerline{\\includegraphics[height=10cm]{%s}\n" % (input_file_name))
            elif i % 4 == 1:
                caption += "{\\bf Top Right}: %s, " % re.sub('_', '-', input_file_name)
                fp.write("\\includegraphics[height=10cm]{%s}}\n\n" % (input_file_name))
            elif i % 4 == 2:
                caption += "{\\bf Bottom Left}: %s, " % re.sub('_', '-', input_file_name)
                fp.write("\\centerline{\\includegraphics[height=10cm]{%s}\n" % (input_file_name))
            elif i % 4 == 3:
                caption += "{\\bf Bottom Right}: %s}" % re.sub('_', '-', input_file_name)
                fp.write("\\includegraphics[height=10cm]{%s}}\n\n" % (input_file_name))
                fp.write("%s\n\n" % caption)
                fp.write("\\end{figure}\n\n")
                open_figure = False
            i += 1
        if open_figure:
            #close the centerline if interrupted when i is odd
            if i % 2 == 1:
                fp.write("}\n\n")
            caption += "}"
            fp.write("%s\n\n" % caption)
            fp.write("\\end{figure}\n\n")
            
        fp.write("\\end{document}\n")
        fp.close()

    def run(self):
    
        for model in Box_plotter_for_landscape_explorers.model_names:
            Box_plotter_for_landscape_explorers.data[model] = self.parse_file(model)
    
        for variable_name in Box_plotter_for_landscape_explorers.plotted_variable_names:
            for start_index in Box_plotter_for_landscape_explorers.data[model]:
                self.Rboxplot(start_index, variable_name)
        if self.options.tex != "":
            self.generate_tex(Box_plotter_for_landscape_explorers.output_fnames)

    
    
    
        
        

        
    
    
    


parser = OptionParser()

parser.add_option("-d", "--directory", dest="directory", help="Directory containing one txt file per batch for one specific algo run(e.g 10 runs of BH)")
parser.add_option("-o", "--output-prefix", dest="prefix", help="Prefix of the boxplots files generated")
parser.add_option("-m", "--models", dest="model_names", help = "List of models that will be represented in the box plots")
parser.add_option("-v", "--variables", dest="plotted_variable_names", help = "List of variables")

parser.add_option("-a", "--all-initial-points", dest="with_all_initial_points", help = "")
parser.add_option("-l", "--latex-fn", dest="tex", help = "Name of latex wrapper")

## Main
#i################################################################################
(options, args) = parser.parse_args()

Box_plotter_for_landscape_explorers(options).run()
