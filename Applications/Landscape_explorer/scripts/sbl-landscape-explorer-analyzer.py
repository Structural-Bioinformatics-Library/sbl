#! /usr/bin/python

#Script running all the analysis that you ever wanted about energy landscapes

#./do_run_stats.py -p -r -s -e ../src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/stratified-results

import SBL
import os
import pdb
import sys
import re
import numpy
import rpy2.robjects as robjects
from optparse import OptionParser
from optparse import OptionGroup
from Batch_manager import *
from PALSE import *
import matplotlib
import matplotlib.pyplot as pyplot
import math

  
## Main classes
#i################################################################################


#Refreshing this script, we have to unify all the analysis.
#In particular, we will run here the analysis and comparisons
#We also make the plots here, and the compilation of the Latex document with its wrapper.

#Line of the log for observing all values
#samples: 1, last energy: -105.157681, temperature: 2.000000, displace delta: 0.210526, 9999 remaining samples

#This class provides the bases for analyzing the run of one landscape explorer
class Landscape_explorer_run_analysis:
        
    __sbl_applications_dir__ = "%s/Applications" % SBL.get_env_or_die("SBL_DIR")
    __energy_path__ = "%s/Core/Molecular_potential_energy/examples/Molecular_potential_energy/build/example_molecular_potential_energy.exe" % SBL.get_env_or_die("SBL_DIR")
    __analyzer_path__ = "%s/Conformational_ensemble_analysis/src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis-lrmsd.exe" % __sbl_applications_dir__
    __comparator_path__ = "%s/Conformational_ensemble_comparison/src/Conformational_ensemble_comparison/build/sbl-conf-ensemble-comparison-lrmsd.exe" % __sbl_applications_dir__

    def __init__(self, minima_file = "", verbose = False):

        self.verbose = verbose
        self.minima_file = minima_file
        
        self.energies = []
        self.temperatures = []
        self.displace_deltas = []
        self.running_time = None

        self.bbox_volume = 0
        self.bbox_median = 0
        self.bbox_diameter = 0
        self.rmsf_mean = 0

        self.minima_found = []
        self.nb_minima_found = 0

    def upload_statistics_from_log(self, log_file):
            
        fp = open(log_file, "r")
        for line in fp:
            rem_stats = re.search(r'^#samples:\ (\d+),\ last\ energy:\ (\-?\d+\.\d+),\ temperature:\ (\d+\.\d+),\ displace\ delta:\ (\d+\.\d+)', line)
            if rem_stats:
                nb_samples    = int(rem_stats.group(1))
                energy        = float(rem_stats.group(2))
                temperature   = float(rem_stats.group(3))
                displace_delta= float(rem_stats.group(4))

                if nb_samples != len(self.energies):
                    self.energies.append(energy)
                    self.temperatures.append(temperature)
                    self.displace_deltas.append(displace_delta)
                    
            rem_time = re.search(r'Total:\ (\d+\.\d+)', line)
            if rem_time:
                self.running_time = float(rem_time.group(1))
        fp.close()
        
        if self.verbose:
            print("Loaded statistics from log:")
            print("-- %d energies: (%f, %f)" % (len(self.energies), min(self.energies), max(self.energies)))
            print("-- %d temperatures: (%f, %f)" % (len(self.temperatures), min(self.temperatures), max(self.temperatures)))
            print("-- %d displace_deltas: (%f, %f)" % (len(self.displace_deltas), min(self.displace_deltas), max(self.displace_deltas)))
            if self.running_time != None:
                print("-- running time: %f" % self.running_time)

    def upload_statistics_from_energy_calculations(self):

        cmd = "%s %s > energies.txt" % (Landscape_explorer_run_analysis.__energy_path__,  self.minima_file)
        if self.verbose:
            print("Computing energies...")
        os.system(cmd)
        fp = open("energies.txt", "r")
        self.energies = [float(f) for f in fp]
        fp.close()
        
        if self.verbose:
            print("Loaded statistics from energy calculations:")
            print("-- %d energies: (%f, %f)" % (len(self.energies), min(self.energies), max(self.energies)))

    def upload_statistics_from_analysis(self):

        cea_stats_db = PALSE_xml_DB()
        cea_stats_db.load_from_directory("tmp", "_cea_statistics.xml")

        bbox_lengths = cea_stats_db.get_all_data_values_from_database("sampling_diversity/bbox/item", float)[0]
        self.bbox_volume = 1
        for length in bbox_lengths:
            self.bbox_volume *= pow(length, 1./float(len(bbox_lengths)))
            
        self.bbox_median = cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_median", float)[0]
        self.bbox_diameter = cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_diameter", float)[0]
        
        rmsf_values = cea_stats_db.get_all_data_values_from_database("sampling_diversity/rmsf/item", float)[0]
        self.rmsf_mean = 0
        for rmsf in rmsf_values:
            self.rmsf_mean += rmsf
        if len(rmsf_values) > 0:
            self.rmsf_mean /= len(rmsf_values)
            
        if self.verbose:
            print("Statistics from analysis:")
            print("-- bounding box volume: %f" % self.bbox_volume)
            print("-- bounding box median: %f" % self.bbox_median)
            print("-- bounding box diameter: %f" % self.bbox_diameter)
            print("-- rmsf mean: %f" % self.rmsf_mean)

    def upload_statistics_from_comparison(self):

        self.minima_found = []
        fp_comp = open("tmp/sbl-conf-ensemble-comparison-lrmsd__common_conformations.txt", "r")
        for line in fp_comp:
            rem_line = re.search(r"\d+\s+(\d+)", line)
            if rem_line:
                self.minima_found.append(int(rem_line.group(1)))
        fp_comp.close()
        self.minima_found = sorted(set(self.minima_found))

        self.nb_minima_found = len(self.minima_found)
        
        if self.verbose:
            print("Statistics from comparison:")
            print("-- number of minima found: %d" % self.nb_minima_found)

    def prepare_minima_file_below_threshold(self, threshold):

        print("Removing input minima below %f..." % threshold)
        minima_below_threshold_filename = "%s_below_threshold.txt" % os.path.splitext(os.path.basename(self.minima_file))[0]
        fp_minima = open(self.minima_file, "r")
        fp_minima_below_threshold = open(minima_below_threshold_filename, "w")
        i = 0
        n = 0
        for line in fp_minima:
            if self.energies[i] <= threshold:
                fp_minima_below_threshold.write(line)
                n += 1
            i += 1
        fp_minima.close()
        fp_minima_below_threshold.close()

        print("%d remaining minima" % n)
        self.minima_file = minima_below_threshold_filename
        
    def run_analysis(self, reference_file, epsilon):

        cmd = "rm -rf tmp; mkdir tmp;"
        
        if self.verbose:
            print("Run conformational ensemble analyser")
        #run the conformational_ensemble_analyzer
        cmd += "%s -v -l -d tmp --sampling-diversity --points-file %s;" % (Landscape_explorer_run_analysis.__analyzer_path__, self.minima_file)
        os.system(cmd)
        
        #upload statistics of interest
        self.upload_statistics_from_analysis()
        
        if self.verbose:
            print("Run conformational ensemble comparison")
        #run the conformational_ensemble_comparator with reference
        cmd = "%s -v -l -d tmp --identity %f --symmetric-difference --points-file %s --points-file %s" % (Landscape_explorer_run_analysis.__comparator_path__, epsilon, self.minima_file, reference_file)
        os.system(cmd)

        #upload statistics of interest
        self.upload_statistics_from_comparison()
               
        
    def plot_one_parameter(self, parameters, parameter_name, smoothing):

        #setting up R object for stat values                                                                                
        rcommand1 = "pdf(\"%s__%s.pdf\")" % (os.path.splitext(os.path.basename(self.minima_file))[0], parameter_name)
        robjects.r(rcommand1)
        robjects.r("par(ps=10)")
        stat_x_R = robjects.FloatVector(range(len(parameters)))
        stat_y_R = robjects.FloatVector(parameters)
        robjects.globalenv["nb_samples"] = stat_x_R
        robjects.globalenv[parameter_name] = stat_y_R
        if smoothing > 0:
            string_plot = "y.loess <- loess(%s ~ nb_samples, span=%.2f, data.frame(x=nb_samples, y=%s))\n" % (parameter_name, smoothing, parameter_name)
            string_plot += "y.predict <- predict(y.loess, data.frame(x=nb_samples))\n"
            string_plot += "plot(nb_samples, y.predict, pch=4, col = 1, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (len(parameters),  min(parameters),  max(parameters))
        else:
            string_plot = "plot(nb_samples, %s, pch=4, col = 1, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))" % (parameter_name, len(parameters),  min(parameters),  max(parameters))
        robjects.r(string_plot)
        robjects.r("par(new=TRUE)")
        
    def plot_two_parameters(self, parameters_x, parameters_y, parameter_name_x, parameter_name_y):

        #setting up R object for stat values
        rcommand1 = "pdf(\"%s__%s_vs_%s.pdf\")" % (os.path.splitext(os.path.basename(self.minima_file))[0], parameter_name_x, parameter_name_y)
        robjects.r(rcommand1)
        robjects.r("par(ps=10)")
        stat_x_R = robjects.FloatVector(parameters_x)
        stat_y_R = robjects.FloatVector(parameters_y)
        robjects.globalenv["%s" % (parameter_name_x)] = stat_x_R
        robjects.globalenv["%s" % (parameter_name_y)] = stat_y_R
        string_plot = "plot(%s,%s, pch=4, col = 1, xlim=c(%.2f, %.2f), ylim=c(%.2f, %.2f))\n" % (parameter_name_x, parameter_name_y, min(parameters_x), max(parameters_x), min(parameters_y), max(parameters_y))
        robjects.r(string_plot)
        robjects.r("par(new=TRUE)")
        
    def plot_energies(self, smoothing):

        self.plot_one_parameter(self.energies, "energy", smoothing)
        
    def plot_temperatures(self, smoothing):
        
        self.plot_one_parameter(self.temperatures, "temperature", smoothing)
        
    def plot_displace_deltas(self, smoothing):
        
        self.plot_one_parameter(self.displace_deltas, "displace_delta", smoothing)
        
    def plot_energies_vs_temperatures(self):

        self.plot_two_parameters(self.energies, self.temperatures, "energy", "temperature")
        
    def plot_energies_vs_displace_deltas(self):

        self.plot_two_parameters(self.energies, self.displace_deltas, "energy", "displace_delta")
        
    def plot_histogram(self, nb_bins = 40):

        pyplot.figure(1)
        fp = open("tmp_energies.txt", "w")
        for v in self.energies:
            fp.write("%f\n" % v)
        fp.close()
        values, base = numpy.histogram(self.energies, bins=nb_bins)

        #logarithm:
        logs = []
        for v in values:
            if v == 0:
                logs.append(0)
            else:
                logs.append(math.log(v))

        #evaluate the cumulative
        pyplot.plot(base[:-1], logs, c='blue')
        pyplot.savefig('%s_energies_histogram.pdf' % os.path.splitext(os.path.basename(self.minima_file))[0])
        
    def plot(self, smoothing):

        self.plot_energies(smoothing)

        if len(self.temperatures) != 0:
            self.plot_temperatures(smoothing)
            self.plot_energies_vs_temperatures()
            
        if len(self.displace_deltas) != 0:
            self.plot_energies_vs_displace_deltas()
            self.plot_displace_deltas(smoothing)
            
        self.plot_histogram()
        
    def load_analysis(self, filename):

        fp = open(filename, "r")

        for line in fp:

            rem_minima_file = re.search(r'minima file: (.+)\n', line)
            if rem_minima_file:
                self.minima_file = rem_minima_file.group(1)

            rem_energies = re.search(r'energies:', line)
            if rem_energies:
                self.energies = []
                values = line.split()[1:-1]
                for i in range(len(values)):
                    self.energies.append(float(values[i]))
                    
            rem_temperatures = re.search(r'temperatures:', line)
            if rem_temperatures:
                self.temperatures = []
                values = line.split()[1:-1]
                for i in range(len(values)):
                    self.temperatures.append(float(values[i]))
                    
            rem_displace_deltas = re.search(r'displace_deltas:', line)
            if rem_displace_deltas:
                self.displace_deltas = []
                values = line.split()[1:-1]
                for i in range(len(values)):
                    self.displace_deltas.append(float(values[i]))

            rem_running_time = re.search(r'running time: (\d*\.?\d*)', line)
            if rem_running_time:
                self.running_time = float(rem_running_time.group(1))

            rem_bbox_volume = re.search(r'bounding box volume: (\d*\.?\d*)', line)
            if rem_bbox_volume:
                self.bbox_volume = float(rem_bbox_volume.group(1))

            rem_bbox_median = re.search(r'bounding box median: (\d*\.?\d*)', line)
            if rem_bbox_median:
                self.bbox_median = float(rem_bbox_median.group(1))

            rem_bbox_diameter = re.search(r'bounding box diameter: (\d*\.?\d*)', line)
            if rem_bbox_diameter:
                self.bbox_diameter = float(rem_bbox_diameter.group(1))

            rem_rmsf_mean = re.search(r'rmsf mean: (\d*\.?\d*)', line)
            if rem_rmsf_mean:
                self.rmsf_mean = float(rem_rmsf_mean.group(1))
                    
            rem_minima_found = re.search(r'minima found:', line)
            if rem_minima_found:
                self.minima_found = []
                values = line.split()[2:-1]
                for i in range(len(values)):
                    self.minima_found.append(int(values[i]))
                    
                self.nb_minima_found = len(self.minima_found)

            fp.close()
        
    def save_analysis(self, filename):

        fp = open(filename, "w")
        fp.write("minima file: %s\n" % self.minima_file)
        fp.write("energies:")
        for e in self.energies:
            fp.write(" %f" % e)
        fp.write("\n")
        if len(self.temperatures) != 0:
            fp.write("temperatures:")
            for t in self.temperatures:
                fp.write(" %f" % t)
            fp.write("\n")
            
        if len(self.displace_deltas) != 0:
            fp.write("displace_deltas:")
            for d in self.displace_deltas:
                fp.write(" %f" % d)
            fp.write("\n")
            
        if self.running_time != None:
            fp.write("running time: %f\n" % self.running_time)
            
        fp.write("bounding box volume: %f\n" % self.bbox_volume)
        fp.write("bounding box median: %f\n" % self.bbox_median)
        fp.write("bounding box diameter: %f\n" % self.bbox_diameter)
        fp.write("rmsf mean: %f\n" % self.rmsf_mean)
        fp.write("minima found:")
        for n in self.minima_found:
            fp.write(" %d" % n)
        fp.write("\n")
        fp.close()        
        
    def run(self, reference_file, do_plot = True, other_analysis = None, smoothing = -1, threshold = None, epsilon = 0.01):
        
        if other_analysis == None:
            rem_prefix = re.search(r'(.*)__minima.txt', self.minima_file)
            if rem_prefix:
                log_filename = rem_prefix.group(1) + "__log.txt"
                if os.path.isfile(log_filename):
                    self.upload_statistics_from_log(log_filename)
                else:
                    self.upload_statistics_from_energy_calculations()
            else:
                self.upload_statistics_from_energy_calculations()
                
            if do_plot:
                self.plot(smoothing)
        else:
            self.minima_file = other_analysis.minima_file
            self.energies = other_analysis.energies
            self.temperatures = other_analysis.temperatures
            self.displace_deltas = other_analysis.displace_deltas
            self.running_time = other_analysis.running_time

        if threshold != None:
            self.prepare_minima_file_below_threshold(threshold)
            
        self.run_analysis(reference_file, epsilon)

#This class provides the bases for analyzing a batch of runs of one landscape explorer
class Landscape_explorer_batch_analysis:
                 
    def __init__(self, batch_name = "batch", verbose = False):

        self.verbose = verbose
        self.batch_name = batch_name
        self.analysis = []

    def run_analysis_for_files(self, minima_files, reference_file, threshold, epsilon):
        
        for minima_file in minima_files:
            if self.verbose:
                print("\n\nRun analysis for file %s" % minima_file)
            self.analysis.append(Landscape_explorer_run_analysis(minima_file, self.verbose))
            self.analysis[-1].run(reference_file, False, None, -1, threshold, epsilon)

        
    def plot_one_parameter(self, parameters, parameter_name, smoothing):

        #what is maximal amount of stat values ?                                                                            
        max_number_of_parameters = 0
        for i in range(len(parameters)):
            if len(parameters[i]) > max_number_of_parameters:
                max_number_of_parameters = len(parameters[i])

        min_stat = 0
        max_stat = 0
        for i in range(len(parameters)):
            if min_stat == 0 or min_stat > min(parameters[i]):
                min_stat = min(parameters[i])
            if max_stat == 0 or max_stat < max(parameters[i]):
                max_stat = max(parameters[i])

        #setting up R object for stat values                                                                                
        rcommand1 = "pdf(\"%s__%s.pdf\")" % (self.batch_name, parameter_name)                                         
        robjects.r(rcommand1)
        robjects.r("par(ps=10)")
        for i in range(len(parameters)):
            stat_x_R = robjects.FloatVector(range(len(parameters[i])))
            stat_y_R = robjects.FloatVector(parameters[i])
            robjects.globalenv["nb_samples_%d" % i] = stat_x_R
            robjects.globalenv["%s_%d" % (parameter_name, i)] = stat_y_R
            if smoothing > 0:
                string_plot = "y.loess <- loess(%s_%d ~ nb_samples_%d, span=%.2f, data.frame(x=nb_samples_%d, y=%s_%d))\n" % (parameter_name, i, i, smoothing, i, parameter_name, i)
                string_plot += "y.predict <- predict(y.loess, data.frame(x=nb_samples_%d))\n" % (i)
                string_plot += "plot(nb_samples_%d,y.predict, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (i, i+1, max_number_of_parameters, min_stat, max_stat)
            else:
                string_plot = "plot(nb_samples_%d,%s_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))" % (i, parameter_name, i, i+1, max_number_of_parameters, min_stat, max_stat)
            robjects.r(string_plot)
            robjects.r("par(new=TRUE)")
        
    def plot_two_parameters(self, parameters_x, parameters_y, parameter_name_x, parameter_name_y):

        min_stat_x = 0
        max_stat_x = 0
        for i in range(len(parameters_x)):
            if min_stat_x == 0 or min_stat_x > min(parameters_x[i]):
                min_stat_x = min(parameters_x[i])
            if max_stat_x == 0 or max_stat_x < max(parameters_x[i]):
                max_stat_x = max(parameters_x[i])

        min_stat_y = 0
        max_stat_y = 0
        for i in range(len(parameters_y)):
            if min_stat_y == 0 or min_stat_y > min(parameters_y[i]):
                min_stat_y = min(parameters_y[i])
            if max_stat_y == 0 or max_stat_y < max(parameters_y[i]):
                max_stat_y = max(parameters_y[i])


        #setting up R object for stat values
        rcommand1 = "pdf(\"%s__%s_vs_%s.pdf\")" % (self.batch_name, parameter_name_x, parameter_name_y)
        robjects.r(rcommand1)
        robjects.r("par(ps=10)")
        for i in range(len(parameters_x)):
            stat_x_R = robjects.FloatVector(parameters_x[i])
            stat_y_R = robjects.FloatVector(parameters_y[i])
            robjects.globalenv["%s_%d" % (parameter_name_x, i)] = stat_x_R
            robjects.globalenv["%s_%d" % (parameter_name_y, i)] = stat_y_R
            string_plot = "plot(%s_%d,%s_%d, pch=4, col = %d, xlim=c(%.2f, %.2f), ylim=c(%.2f, %.2f))\n" % (parameter_name_x, i, parameter_name_y, i, i+1, min_stat_x, max_stat_x, min_stat_y, max_stat_y)
            robjects.r(string_plot)
            robjects.r("par(new=TRUE)")
        
    def plot_energies(self, smoothing):

        energies = []
        for a in self.analysis:
            energies.append(a.energies)
        self.plot_one_parameter(energies, "energy", smoothing)
        
    def plot_temperatures(self, smoothing):
        
        temperatures = []
        for a in self.analysis:
            if len(a.temperatures) != 0:
                temperatures.append(a.temperatures)
        self.plot_one_parameter(temperatures, "temperature", smoothing)
        
    def plot_displace_deltas(self, smoothing):
        
        displace_deltas = []
        for a in self.analysis:
            if len(a.displace_deltas) != 0:
                displace_deltas.append(a.displace_deltas)
        self.plot_one_parameter(displace_deltas, "displace_delta", smoothing)
        
    def plot_energies_vs_temperatures(self):

        energies = []
        temperatures = []
        for a in self.analysis:
            if len(a.temperatures) != 0:
                energies.append(a.energies)
                temperatures.append(a.temperatures)
        self.plot_two_parameters(energies, temperatures, "energy", "temperature")
        
    def plot_energies_vs_displace_deltas(self):

        energies = []
        displace_deltas = []
        for a in self.analysis:
            if len(a.displace_deltas) != 0:
                energies.append(a.energies)
                displace_deltas.append(a.displace_deltas)
        self.plot_two_parameters(energies, displace_deltas, "energy", "displace_delta")
               
    def plot(self, smoothing):
        
        if self.verbose:
            print("Plot statistics")
            
        self.plot_energies(smoothing)
        self.plot_temperatures(smoothing)
        self.plot_displace_deltas(smoothing)
        self.plot_energies_vs_temperatures()
        self.plot_energies_vs_displace_deltas()
                
    def save_analysis_summary(self, filename):

        if self.verbose:
            print("Save overall statistics")
            
        fp = open(filename, "w")
        fp.write("batch name: %s\n" % self.batch_name)
        fp.write("running time:")
        nb_finished_runs = 0
        for a in self.analysis:
            if a.running_time != None:
                fp.write(" %f" % a.running_time)
                nb_finished_runs += 1
        fp.write("\n")
        fp.write("number of runs: %d\n" % len(self.analysis))
        fp.write("number of finished runs: %d\n" % nb_finished_runs)
        fp.write("number of minima:")
        for a in self.analysis:
            fp.write(" %d" % len(a.energies))
        fp.write("\n")
        fp.write("mean energy:")
        for a in self.analysis:
            fp.write(" %f" % numpy.mean(a.energies))
        fp.write("\n")
        fp.write("median energy:")
        for a in self.analysis:
            fp.write(" %f" % numpy.median(a.energies))
        fp.write("\n")
        fp.write("bounding box volume:")
        for a in self.analysis:
            fp.write(" %f" % a.bbox_volume)
        fp.write("\n")
        fp.write("bounding box median:")
        for a in self.analysis:
            fp.write(" %f" % a.bbox_median)
        fp.write("\n")
        fp.write("bounding box diameter:")
        for a in self.analysis:
            fp.write(" %f" % a.bbox_diameter)
        fp.write("\n")
        fp.write("rmsf mean:")
        for a in self.analysis:
            fp.write(" %f" % a.rmsf_mean)
        fp.write("\n")
        
        fp.write("nb minima found:")
        for a in self.analysis:
            fp.write(" %d" % a.nb_minima_found)
        fp.write("\n")
        
        all_minima = []
        for a in self.analysis:
            all_minima.extend(a.minima_found)
        all_minima = sorted(set(all_minima))
        fp.write("minima found:")
        for a in all_minima:
            fp.write(" %d" % a)
        fp.write("\n")
        
        fp.close()  
        
    def run(self, minima_files, reference_file, smoothing, no_plot, threshold, epsilon):
        
        self.run_analysis_for_files(minima_files, reference_file, threshold, epsilon)
        if not no_plot:
            self.plot(smoothing)
        self.save_analysis_summary("%s__overall_stats.txt" % self.batch_name)
        
    def run_over_directory(self, directory, reference_file, smoothing, no_plot = False, threshold = None, epsilon = 0.01):
        
        minima_files = []

        for item in os.listdir(directory):
            
            if os.path.isfile(os.path.join(directory, item)):
                rem_minima_file = re.search(r'__minima\.txt', item)
                if rem_minima_file:
                    minima_files.append(os.path.join(directory, item))

        self.run(minima_files, reference_file, smoothing, no_plot, threshold, epsilon)
        
    def run_over_sub_directories(self, directory, reference_file, smoothing, no_plot = False, threshold = None, epsilon = 0.01):
        
        minima_files = []

        for item in os.listdir(directory):      
            if os.path.isdir(os.path.join(directory, item)):
                valid_file = False
                minima_file = ""
                for item2 in os.listdir(os.path.join(directory, item)):
                    if os.path.isfile(os.path.join(os.path.join(directory, item), item2)):
                        rem_log_file = re.search(r'__log\.txt', item2)
                        if rem_log_file:
                            valid_file = True
                        rem_minima_file = re.search(r'__minima\.txt', item2)
                        if rem_minima_file:
                            minima_file = os.path.join(os.path.join(directory, item), item2)
                if valid_file:
                    minima_files.append(minima_file)

        self.run(minima_files, reference_file, smoothing, no_plot, threshold, epsilon)

#This class provides the bases for ploting barplots comparing different batches
class Landscape_explorer_batch_comparator:

    def __init__(self, prefix = "", verbose = False):

        self.prefix = prefix
        self.verbose = verbose

        self.data_models = {}
        #self.plotted_variable_names = {"time":"Run time", "nb_minima": "Num. minima", "minima_nb_found_minima" : "Num. minima",  "minima_found_minima_overall" : "Num. minima", "minima_bbox_medians": "BBox side: median length", "minima_diameters": "BBox: diameter", "minima_bbox_volumes" : "BBox: volume", "minima_mean_rmsf": "Mean RMSF", "minima_mean_energy": "Mean energy", "minima_median_energy": "Median energy", "minima_nb_unfound_minima": "Num. novel minima"}
        self.plotted_variable_names = {"time":"Run time", "nb_minima": "Num. minima", "minima_nb_found_minima" : "Num. minima", "minima_bbox_medians": "BBox side: median length", "minima_diameters": "BBox: diameter", "minima_bbox_volumes" : "BBox: volume", "minima_mean_rmsf": "Mean RMSF", "minima_mean_energy": "Mean energy", "minima_median_energy": "Median energy"}
        
    def load_statistics(self, model):

        data_model = {}

        filename = "%s__overall_stats.txt" % model
        fp = open(filename, "r")

        for line in fp:

            rem_nb_finished_jobs = re.search(r"^number of finished runs: (\d+)", line)
            if rem_nb_finished_jobs:
                data_model["nb_finished_jobs"] = int(rem_nb_finished_jobs.group(1))

            rem_nb_total_jobs = re.search(r"^number of runs: (\d+)", line)
            if rem_nb_total_jobs:
                data_model["nb_total_jobs"] = int(rem_nb_total_jobs.group(1))

            rem_time = re.search(r"^running time: (.*)", line)
            if rem_time:
                times = rem_time.group(1).split()
                if len(times) > 0:
                    data_model["time"] = []
                    for t in times:
                        data_model["time"].append(float(t))

            rem_nb_minima = re.search(r"^number of minima: (.*)", line)
            if rem_nb_minima:
                nb_minimas = rem_nb_minima.group(1).split()
                if len(nb_minimas) > 0:
                    data_model["nb_minima"] = []
                    for t in nb_minimas:
                        data_model["nb_minima"].append(int(t))

            rem_minima_nb_found_minima = re.search(r"^nb minima found: (.*)", line)
            if rem_minima_nb_found_minima:
                minima_nb_found_minimas = rem_minima_nb_found_minima.group(1).split()
                data_model["minima_nb_found_minima"] = []
                for t in minima_nb_found_minimas:
                    data_model["minima_nb_found_minima"].append(int(t))

            rem_minima_bbox_medians = re.search(r"^bounding box median: (.*)", line)
            if rem_minima_bbox_medians:
                minima_bbox_medians = rem_minima_bbox_medians.group(1).split()
                data_model["minima_bbox_medians"] = []
                for t in minima_bbox_medians:
                    data_model["minima_bbox_medians"].append(float(t))

            rem_minima_diameters = re.search(r"^bounding box diameter: (.*)", line)
            if rem_minima_diameters:
                minima_diameters = rem_minima_diameters.group(1).split()
                data_model["minima_diameters"] = []
                for t in minima_diameters:
                     data_model["minima_diameters"].append(float(t))
         
            rem_minima_volumes = re.search(r"^bounding box volume: (.*)", line)
            if rem_minima_volumes:
                minima_volumes = rem_minima_volumes.group(1).split()
                data_model["minima_bbox_volumes"] = []
                for t in minima_volumes:
                    data_model["minima_bbox_volumes"].append(float(t))    

            rem_minima_mean_rmsf = re.search(r"rmsf mean: (.*)", line)
            if rem_minima_mean_rmsf:
                minima_mean_rmsfs = rem_minima_mean_rmsf.group(1).split()
                data_model["minima_mean_rmsf"] = []
                for t in minima_mean_rmsfs:
                    data_model["minima_mean_rmsf"].append(float(t))

            rem_minima_mean_energy = re.search(r"^mean energy: (.*)", line)
            if rem_minima_mean_energy:
                minima_mean_energys = rem_minima_mean_energy.group(1).split()
                data_model["minima_mean_energy"] = []
                for t in minima_mean_energys:
                    data_model["minima_mean_energy"].append(float(t))

            rem_minima_median_energy = re.search(r"^median energy: (.*)", line)
            if rem_minima_median_energy:
                minima_median_energys = rem_minima_median_energy.group(1).split()
                data_model["minima_median_energy"] = []
                for t in minima_median_energys:
                    data_model["minima_median_energy"].append(float(t))


        fp.close()
        return data_model

    def plot(self, plotted_variable_name):

        model_names = []
        for name in self.data_models.keys():
            
            model_names.append(name.replace('-', '_'))
      
        rcommand = "library(ggplot2)"
        robjects.r(rcommand)

        plot_name = "%s_%s" % (self.prefix, plotted_variable_name)  
        rcommand = "pdf(\""+plot_name+".pdf\")"
        robjects.r(rcommand)
        robjects.r("par(pdf=%d)" % 16)

        x_R = robjects.StrVector(model_names)
        robjects.globalenv["model_names"] = x_R

        r_name_concatenated = "%s" % (plotted_variable_name)
        robjects.globalenv[r_name_concatenated] = robjects.FloatVector([])    

       # rcommand0 = "data_r <- data.frame("
        all_plotted_variable_values = []
        all_model_names_rep =[]
        for model_name in self.data_models.keys():
            if plotted_variable_name in self.data_models[model_name].keys():
                x = [model_name]
                nb_times = len(self.data_models[model_name][plotted_variable_name])
                #repeated_x = [i] * nb_times
                #all_model_names_rep.extend(repeated_x)
                repeated_x = x * nb_times
                all_model_names_rep.extend(repeated_x)
                all_plotted_variable_values.extend(self.data_models[model_name][plotted_variable_name])
            
        i = 0
        x_R = robjects.StrVector(all_model_names_rep)
        #x_R = robjects.FloatVector(all_model_names_rep)
        var_name_x = "algo_vec"
        var_name_y = "%s" % (plotted_variable_name)
        robjects.globalenv[var_name_x] = x_R
        y_R = robjects.FloatVector(all_plotted_variable_values)
        robjects.globalenv[var_name_y] = y_R
        rcommand0  =  "data_r<- data.frame(Algo = %s , %s = %s)\n" % (var_name_x, plotted_variable_name, var_name_y)
        
        
        if self.verbose:
            print(robjects.r(rcommand0))
        else:
            robjects.r(rcommand0)
            
        rcommand1 = "p1 <- ggplot(data = data_r, aes(x = factor(Algo) , y = %s))" % (plotted_variable_name)
        rcommand1 += " + geom_boxplot(aes(fill=Algo))"

        rcommand1 += " + guides(fill=FALSE)"
        rstrcomm = " + theme(text = element_text(size=20), axis.text.y = element_text(size = 20),axis.title.x = element_blank(),legend.position=\"none\")" 
        #print rstrcomm
        rcommand1 += rstrcomm
        rcommand1 += " + ylab(\"%s\")"% self.plotted_variable_names[plotted_variable_name]

        rcommand1 += " + geom_point(aes(color = Algo))"
        rcommand1 += " + scale_colour_manual(labels = c("
        i = 0
        for model_name in self.data_models.keys():
            i += 1
            rcommand1 += "\"" + model_name + "\""
            if i < len(self.data_models.keys()):
                rcommand1 += ", "
        rcommand1  += "), values = c("
        i = 0
        for model_name in self.data_models.keys():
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
            if i < len(self.data_models.keys()):
                rcommand1 += ", "
        rcommand1 += "))"

        rcommand1 += " + scale_fill_manual(labels = c("
        i = 0
        for model_name in self.data_models.keys():
            i += 1
            rcommand1 += "\"" + model_name + "\""
            if i < len(self.data_models.keys()):
                rcommand1 += ", "
        rcommand1 += "), values = c("
        i = 0
        for model_name in self.data_models.keys():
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
            if i < len(self.data_models.keys()):
                rcommand1 += ", "
        rcommand1  += "))"

        rcommand1 += " + xlim("
        i = 0
        for model_name in self.data_models.keys():
            if i > 0:
                rcommand1 += ", "
            i += 1
            rcommand1 += "\"" + model_name + "\"" 
        rcommand1 += ")"

        if self.verbose:
            print(robjects.r(rcommand1))
        else:
            robjects.r(rcommand1)
            
        robjects.r("dev.off()")

    def run(self, models_list):

        for model in models_list.split(";"):
            self.data_models[model] = self.load_statistics(model)
        print(self.plotted_variable_names)
        for plotted_variable_name in self.plotted_variable_names.keys():
            print("POULPE")
            print(plotted_variable_name)
            self.plot(plotted_variable_name)
            
## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-v", "--verbose", dest="verbose", action="store_true", help="Verbose mode")

group_single = OptionGroup(parser, "Single File", "Options related to the analysis of a single minima file.")
group_single.add_option("-f", "--filename", dest="filename", help="Run analysis over a unique run")
group_single.add_option("-r", "--reference", dest="reference_filename", help="Use conformations in this file as reference minima", default="/proj/abs/data/tmp/croth/mols_archives/landscapes/bln/oakley_wales_data/pathsample-mins-10-lowest.pointd")
group_single.add_option("-t", "--threshold", dest="threshold", help="Only consider input minima under the given threshold during analysis and comparisons", type="float")
group_single.add_option("-e", "--epsilon", dest="epsilon", help="Epsilon value on the distance under which two conformations are considered equal", type="float", default=0.01)
group_single.add_option("--smoothing", dest="smoothing", type="float", help="Smoothing factor when plotting curves (e.g, 0.05)", default=-1)
group_single.add_option("--no-plot", dest="no_plot", default=False, action="store_true", help="Does not plot.")

group_batch = OptionGroup(parser, "Batch", "Options related to the analysis of a batch of minima files.")
group_batch.add_option("-d", "--directory", dest="directory", help="Run analysis over all minima files listed in the given directory")
group_batch.add_option("-s", "--sub-directory", dest="sub_directory", help="Run analysis over all minima files listed in the subdirectories of the given directory")
group_batch.add_option("-m", "--model-name", dest="model_name", help="Name of the model representing the batch", default="batch")

group_batches = OptionGroup(parser, "Batches", "Options related to the comparison of several batches of minima files.")
group_batches.add_option("-l", "--list-models", dest="list_models", help="List of models to compare")
group_batches.add_option("--compare-prefix", dest="compare_prefix", help="Prefix to add to all box plots files", default="compare_models")

group_exe = OptionGroup(parser, "Executable Paths", "Options for specifying paths to executable, if not in standard locations.")
group_exe.add_option("--energy-path", dest="energy_path", help="Path to the executable computing the energy of conformations")
group_exe.add_option("--analyzer-path", dest="analyzer_path", help="Path to the executable analyzing the conformations")
group_exe.add_option("--comparator-path", dest="comparator_path", help="Path to the executable comparing the conformations")


parser.add_option_group(group_single)
parser.add_option_group(group_batch)
parser.add_option_group(group_batches)
parser.add_option_group(group_exe)

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.filename and (options.directory or options.sub_directory):
    sys.exit("Can only run analysis over one file OR over a batch.")
if options.directory and options.sub_directory:
    sys.exit("Conflict in options: directory and subdirectory.")
if options.filename and options.model_name not in "batch":
    sys.exit("Model name option allowed only for batch analysis.")
if options.filename and options.compare_prefix not in "compare_models":
    sys.exit("Conflict in options: filename and compare-prefix.")
if (options.directory or options.sub_directory) and options.compare_prefix not in "compare_models":
    sys.exit("Conflict in options: directory and compare-prefix.")
if (options.directory or options.sub_directory) and options.list_models:
    sys.exit("Conflict in options: directory and list-models.")

if options.energy_path:
    Landscape_explorer_run_analysis.__energy_path__ = options.energy_path
if options.analyzer_path:
    Landscape_explorer_run_analysis.__analyzer_path__ = options.analyzer_path
if options.comparator_path:
    Landscape_explorer_run_analysis.__comparator_path__ = options.comparator_path
    
if options.filename:
    analyzer = Landscape_explorer_run_analysis(options.filename, options.verbose)
    analyzer.run(options.reference_filename, not options.no_plot, None, options.smoothing, options.threshold, options.epsilon)

if options.directory:
    analyzer = Landscape_explorer_batch_analysis(options.model_name, options.verbose)
    analyzer.run_over_directory(options.directory, options.reference_filename, options.smoothing, options.no_plot, options.threshold, options.epsilon)

if options.sub_directory:
    analyzer = Landscape_explorer_batch_analysis(options.model_name, options.verbose)
    analyzer.run_over_sub_directories(options.sub_directory, options.reference_filename, options.smoothing, options.no_plot, options.threshold, options.epsilon)

if options.list_models:
    analyzer = Landscape_explorer_batch_comparator(options.compare_prefix, options.verbose)
    analyzer.run(options.list_models)
