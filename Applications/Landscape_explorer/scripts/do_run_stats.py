#! /usr/bin/python

#Script running all the analysis that you ever wanted about energy landscapes

#./do_run_stats.py -p -r -s -e ../src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/stratified-results

import os
import pdb
import sys
import re
import rpy2.robjects as robjects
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


#Refreshing this script, we have to unify all the analysis.
#In particular, we will run here the analysis and comparisons
#We also make the plots here, and the compilation of the Latex document with its wrapper.

#Line of the log for observing all values
#samples: 1, last energy: -105.157681, temperature: 2.000000, displace delta: 0.210526, 9999 remaining samples

#This class provides the bases for analyzing the run of one landscape explorer
class Landscape_explorer_run_analysis:

    def __init__(self, minima_file = ""):

        self.minima_file = minima_file
        
        self.__sbl_applications_dir__ = "%s/Applications" % getenv_or_die("SBL_DIR")
        self.__analyzer_path__ = "%s/Conformational_ensemble_analysis/src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe" % self.__sbl_applications_dir__
        self.__comparator_path__ = "%s/Conformational_ensemble_comparison/src/Conformational_ensemble_comparison/build/sbl-conf-ensemble-comparison.exe" % self.__sbl_applications_dir__
        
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
            rem_stats = re.search(r'^#samples:\ (\d+),\ last\ energy:\ (\-?\d+\.\d+),\ temperature:\ (\d+\.\d+),\ displace\ delta:\ (\d+\.\d+),', line)
            if rem_stats:
                nb_samples    = int(rem_stats.group(1))
                energy        = float(rem_stats.group(2))
                temperature   = float(rem_stats.group(3))
                displace_delta= float(rem_stats.group(4))

                if nb_samples != len(self.energies):
                    self.energies.append(energy)
                    self.temperatures.append(temperature)
                    self.displace_deltas.append(displace_delta)
                    
            rem_time = re.search(r'Total\ time:\ (\d+\.\d+)', line)
            if rem_time:
                self.running_time = rem_time.group(1)
        fp.close()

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

    def upload_statistics_from_comparison(self):

        self.minima_found = []
        fp_comp = open("tmp/sbl-conf-ensemble-comparison__symmetric_difference.txt", "r")
        for line in fp_comp:
            rem_line = re.search(r"\d+\s+(\d+)", line)
            if rem_line:
                self.minima_found.append(int(rem_line.group(1)))
        fp_comp.close()

        self.nb_minima_found = len(self.minima_found)
        

    def run_analysis(self, reference_file):

        cmd = "rm -rf tmp; mkdir tmp;"
        
        #run the conformational_ensemble_analyzer
        cmd += "%s -v -l -d tmp --sampling-diversity --points-file %s;" % (self.__analyzer_path__, self.minima_file)
        
        #run the conformational_ensemble_comparator with reference
        cmd += "%s -v -l -d tmp --symmetric-difference --points-file %s --points-file %s" % (self.__comparator_path__, self.minima_file, reference_file)
        os.system(cmd)

        #upload statistics of interest
        self.upload_statistics_from_analysis()
        self.upload_statistics_from_comparison()
        
        """
        #run the conformational_ensemble_comparator with below100
        take only the below 100 ??
        cmd = "rm -rf tmp; mkdir tmp; %s -v -l -d tmp --sampling-diversity --points-file %s --points-file /proj/abs/data/tmp/croth/mols_archives/landscapes/bln/oakley_wales_data/pathsample-mins-energy-below--100.pointd" % (self.__comparator_path__, output_dir, minima_below_100_file)
        os.system(cmd)
        """
        
        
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
            string_plot += "plot(nb_samples,y.predict, pch=4, col = 1, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (len(parameters),  min(parameters),  max(parameters))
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
        
    def plot(self, smoothing):

        self.plot_energies(smoothing)
        self.plot_temperatures(smoothing)
        self.plot_displace_deltas(smoothing)
        self.plot_energies_vs_temperatures()
        self.plot_energies_vs_displace_deltas()
        
    def run(self, reference_file, smoothing, other_analysis = None):

        if other_analysis == None:
            rem_prefix = re.search(r'(.*)__minima.txt', self.minima_file)
            self.upload_statistics_from_log(rem_prefix.group(1) + "__log.txt")
            self.plot(smoothing)
        else:
            self.minima_file = other_analysis.minima_file
            self.energies = other_analysis.energies
            self.temperatures = other_analysis.temperatures
            self.displace_deltas = other_analysis.displace_deltas
            self.running_time = other_analysis.running_time
            
        self.run_analysis(reference_file)

#Top 10
analyzer_top_10 = Landscape_explorer_run_analysis("../src/Landscape_explorer/build/sbl-landexp-BH-BLN__minima.txt")
analyzer_top_10.run("/proj/abs/data/tmp/croth/mols_archives/landscapes/bln/oakley_wales_data/pathsample-mins-10-lowest.pointd", 0.1)

#Below 100
#analyzer_below_100 = Landscape_explorer_run_analysis() 
#analyzer_below_100.run("/proj/abs/data/tmp/croth/mols_archives/landscapes/bln/oakley_wales_data/pathsample-mins-energy-below--100.pointd", 0.01, analyzer_top_10)

"""
#This class provides the bases for analyzing the runs in a batch of landscape explorers
class Landscape_explorer_batch_analysis:

    def __init__(self):
        
        analysis = []
        
    #visit each log file in the batch and upload the statistics
    def __upload_statistics_from_batch__(self, batch_directory):

        for subdir in os.listdir(batch_directory):
            subdir_path = os.path.join(batch_directory, subdir)
            if os.path.isdir(subdir_path):
                for filename in os.listdir(subdir_path):
                    filename_path = os.path.join(subdir_path, filename)
                    rem_logfile = re.search(r'__log.txt$', filename)
                    if rem_logfile:
                        self.analysis.append(Landscape_explorer_run_analysis())
                        self.analysis[-1].upload_statistics_from_log(filename_path)

        
    def __run_analysis_for_batch__(self, batch_directory):

        for subdir in os.listdir(batch_directory):
            subdir_path = os.path.join(batch_directory, subdir)
            if os.path.isdir(subdir_path):
                for filename in os.listdir(subdir_path):
                    filename_path = os.path.join(subdir_path, filename)
                    rem_minima = re.search(r'__minima.txt$', filename)
                    if rem_minima:
                        Landscape_explorer_run_analyser().run_analysis(filename_path)
                        analysis.append([])
                        analysis[-1].append()

        return analysis











    
class Landscape_explorer_analyser:

    def __init__(self):

        self.__sbl_applications_dir__       = "%s/Applications" % getenv_or_die("SBL_DIR")
        self.__customize_name_script_path__ = "%s/Landscape_explorer/scripts/customize_name.py" % self.__sbl_applications_dir__
        self.__conformation_ensembles_analyser_script_path__ = "%s/Conformational_ensemble_analysis/scripts/do_run_stats.py" % self.__sbl_applications_dir__
        self.__conformation_ensembles_stats_script_path__ = "%s/Conformational_ensemble_analysis/scripts/sbl_cea_stats.py" % self.__sbl_applications_dir__

        self.__quencher_path__ = "%s/Transition_graph_of_energy_landscape_builders/src/Transition_graph_of_energy_landscape_builders/build/sbl-bln-quencher.exe" % self.__sbl_applications_dir__
        self.__analyzer_path__ = "%s/Conformational_ensemble_analysis/src/Conformational_ensemble_analysis/build/sbl-conf-ensemble-analysis.exe" % self.__sbl_applications_dir__
        self.__comparator_path__ = "%s/Conformational_ensemble_comparison/src/Conformational_ensemble_comparison/build/sbl-conf-ensemble-comparison.exe" % self.__sbl_applications_dir__
        self.__energy_calculator_path__ = "%s/Third_party_libraries/BLN/src/BLN_energy.exe" % getenv_or_die("SBL_DIR")
    def __get_start_points__(self, directory, model_name):

        start_points = []
        for run_dir in os.listdir(directory):
            if os.path.isdir(os.path.join(directory, run_dir)):
                for fname in os.listdir(os.path.join(directory, run_dir)):
                    rem_run_dir = re.search(r'.*start_(\d+).*', run_dir)
                    if rem_run_dir:
                        start_points.append(int(rem_run_dir.group(1)))
        return sorted(set(start_points))
        
    def __find_time_from_log__(self, fname):

        fp_log = open(fname, 'r')
        for line in fp_log:
            rem_total_time = re.match(r'^Total:\s(\d+\.?\d*)\s*$', line)
            if rem_total_time:
                fp_log.close()
                return [True, float(rem_total_time.group(1))]

        fp_log.close()
        return [False, 0]
        
    def __record_info_from_log__(self, directory, fname, model_name, run_dir):

        fp_log = open(fname, 'r')
        fp_energies = open("%s/%s/%s_energies.txt" % (directory, model_name, run_dir), 'w')
        fp_deltas = open("%s/%s/%s_deltas.txt" % (directory, model_name, run_dir), 'w')
        fp_temperatures = open("%s/%s/%s_temperatures.txt"% (directory, model_name, run_dir),  'w')

        last_index = -1
        for line in fp_log:
            rem_nb_samples = re.search(r'samples:\s+(\d+)', line)
            rem_energy = re.search(r'energy:\s+(\-?\d+\.?\d*)', line)
            rem_delta = re.search(r'delta:\s+(\-?\d+\.?\d*)', line)
            rem_temperature = re.search(r'temperature:\s+(\-?\d+\.?\d*)', line)
            if rem_nb_samples:
                if last_index < int(rem_nb_samples.group(1)):
                    last_index = int(rem_nb_samples.group(1))
                    if rem_energy:
                        fp_energies.write("%s\n" % rem_energy.group(1))
                    if rem_temperature:
                        fp_temperatures.write("%s\n" % rem_temperature.group(1))
                    if rem_delta:
                        fp_deltas.write("%s\n" % rem_delta.group(1))

        fp_log.close()
        fp_energies.close()
        fp_deltas.close()
        fp_temperatures.close()
        
        
    def __record_info_from_all_logs__(self, directory, model_name, start_point, fp):

        nb_finished_job = 0
        nb_total_job    = 0
        times = []
        for run_dir in os.listdir(directory):
            if os.path.isdir(os.path.join(directory, run_dir)):
                rem_run_dir = re.search(r'.*start_%d.*' % start_point, run_dir)
                if rem_run_dir:
                    for fname in os.listdir(os.path.join(directory, run_dir)):
                        if os.path.isfile(os.path.join(os.path.join(directory, run_dir), fname)):
                            rem_log = re.search(r'(.*)__log.txt$', fname)
                            if rem_log:
                                [found_time, time]= self.__find_time_from_log__(os.path.join(os.path.join(directory, run_dir), fname))
                                self.__record_info_from_log__(directory, os.path.join(os.path.join(directory, run_dir), fname), model_name, run_dir)
                                if found_time:
                                    nb_finished_job += 1
                                    times.append(time)
                                nb_total_job += 1

        fp.write('nb_finished_jobs %d\n'% nb_finished_job)
        fp.write('nb_total_jobs    %d\n'% nb_total_job)
        times.sort()
        fp.write("time")
        for t in times:
            fp.write(' %.2f'% t)
        fp.write("\n")

    def __record_info_from_all_explorer_xml__(self, directory, model_name, start_point):

        for run_dir in os.listdir(directory):
            if os.path.isdir(os.path.join(directory, run_dir)):
                rem_run_dir = re.search(r'.*start_%d.*' % start_point, run_dir)
                if rem_run_dir:

                    for xml_file in os.listdir(os.path.join(directory, run_dir)):
                        rem_xml_file = re.search(r'.*_landscape_sampler\.xml$', xml_file)
                        if rem_xml_file:
                            
                            database = PALSE_xml_DB()
                            database.load_from_directory(os.path.join(directory, run_dir), xml_file)
                    
                            temperatures = database.get_all_data_values_from_database("accept/temperatures/item", float)[0]
                            fp_temp = open("%s/%s/%s__temperatures.txt" % (directory, model_name, run_dir), "w")
                            for temp in temperatures:
                                fp_temp.write("%.5f\n" % temp)
                            fp_temp.close()
                    
                            deltas = database.get_all_data_values_from_database("extend/deltas/item", float)[0]                    
                            fp_delta = open("%s/%s/%s__deltas.txt" % (directory, model_name, run_dir), "w")
                            for delta in deltas:
                                fp_delta.write("%.5f\n" % delta)
                            fp_delta.close()
        
    def __record_number_of_samples__(self, directory, model_name, start_point, is_samples, fp):

        run_dir = "%s/%s" % (directory, model_name)

        nb_samples = []
        for fname in os.listdir(run_dir):
            if is_samples:
                rem_file = re.search(r"start_%d.*__samples.txt" % start_point, fname)
            else:
                rem_file = re.search(r"start_%d.*__minima.txt" % start_point, fname)
            if rem_file:
                cmd = "wc -l %s > nb_samples.txt" % (os.path.join(run_dir, fname))
                os.system(cmd)
                fp_nb_samples = open("nb_samples.txt", "r")
                for line in fp_nb_samples:
                    rem_nb = re.search(r'(\d+)', line)
                    print(line)
                    if rem_nb:
                        nb_samples.append(int(rem_nb.group(1)))
                fp_nb_samples.close()

        nb_samples.sort()
        if is_samples:
            fp.write("nb_samples")
        else:
            fp.write("nb_minima")
        for n in nb_samples:
            fp.write(' %d'% n)
        fp.write('\n')

    def __record_info_from_all_comparisons__(self, model_name, start_point, is_samples, fp):

        comp_dir = "sbl-conf-ensemble-comparison-%s-" % model_name
        if is_samples:
            comp_dir += "samples"
        else:
            comp_dir += "minima"
            
        all_minima_found = []
        for fname in os.listdir(comp_dir):
            rem_file = re.search(r"start_%d.*__symmetric_difference\.txt" % start_point, fname)
            if rem_file:
                minima_found = []
                fp_comp = open(os.path.join(comp_dir, fname), "r")
                for line in fp_comp:
                    rem_line = re.search(r"\d+\s+(\d+)", line)
                    if rem_line:
                        minima_found.append(int(rem_line.group(1)))
                fp_comp.close()
                all_minima_found.append(set(sorted(minima_found)))
            
        
        #number of found minima in top 10 for each run
        nb_minima_found = []
        for minima_found in all_minima_found:
            nb_minima_found.append(len(minima_found))
        if is_samples:
            fp.write("samples_nb_found_minima")
        else:
            fp.write("minima_nb_found_minima")  
        for nb_minima in sorted(nb_minima_found):
            fp.write(' %d'% nb_minima)
        fp.write('\n')

        #found minima in top 10 overall runs
        minima_found = []
        for m in all_minima_found:
            minima_found.extend(m)
        if is_samples:
            fp.write("samples_minima_indices_overall")
        else:
            fp.write("minima_minima_indices_overall")   
        for m in set(sorted(minima_found)):
            fp.write(' %d'% m)
        fp.write('\n')

    def __record_info_from_all_analysis__(self, model_name, start_point, is_samples, fp):

        analysis_dir = "sbl-conf-ensemble-analysis-%s-" % model_name
        if is_samples:
            analysis_dir += "samples"
        else:
            analysis_dir += "minima"
            
        cea_stats_db = PALSE_xml_DB()
        cea_stats_db.load_from_directory(analysis_dir, "start_%d" % start_point)

        all_bbox_lengths = sorted(cea_stats_db.get_all_data_values_from_database("sampling_diversity/bbox/item", float))  
        bbox_volumes = []
        for bbox_lengths in all_bbox_lengths:
            bbox_volume = 1
            for length in bbox_lengths:
                bbox_volume *= pow(length, 1./float(len(bbox_lengths)))
            bbox_volumes.append(bbox_volume) 
        if is_samples:
            fp.write("samples_bbox_volumes")
        else:
            fp.write("minima_bbox_volumes") 
        for volume in sorted(bbox_volumes):
            fp.write(' %.2f'% volume)
        fp.write('\n')

        bbox_medians = sorted(cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_median", float))  
        if is_samples:
            fp.write("samples_bbox_medians")
        else:
            fp.write("minima_bbox_medians")     
        for med in bbox_medians:
            fp.write(' %.2f'% med)
        fp.write('\n')

        bbox_diameters = sorted(cea_stats_db.get_leftmost_data_values_from_database("sampling_diversity/bbox_diameter", float))
        if is_samples:
            fp.write("samples_diameters")
        else:
            fp.write("minima_diameters")     
        for d in bbox_diameters:
            fp.write(' %.2f'% d)
        fp.write('\n')

        rmsf_values = cea_stats_db.get_all_data_values_from_database("sampling_diversity/rmsf/item", float)
        rmsf_means = []
        for rmsf_list in rmsf_values:
            rmsf_mean = 0
            for rmsf in rmsf_list:
                rmsf_mean += rmsf
            if len(rmsf_list) > 0:
                rmsf_means.append(rmsf_mean/len(rmsf_list))
        if is_samples:
            fp.write("samples_mean_rmsf")
        else:
            fp.write("minima_mean_rmsf")   
        for rmsf in sorted(rmsf_means):
            fp.write(' %.2f'% rmsf)
        fp.write('\n')

    def __record_info_from_all_energies__(self, directory, model_name, start_point, is_samples, fp):

        run_dir = "%s/%s" % (directory, model_name)

        mean_energies = []
        median_energies = []    
        for fname in os.listdir(run_dir):
            if is_samples:
                rem_file = re.search(r"start_%d.*__samples.txt" % start_point, fname)
            else:
                rem_file = re.search(r"start_%d.*__minima.txt" % start_point, fname)
            if rem_file:
                cmd = "%s %s > energies.txt" % (self.__energy_calculator_path__, os.path.join(run_dir, fname))
                os.system(cmd)
                fp_energies = open("energies.txt", "r")
                energies = []
                for line in fp_energies:
                    rem_energy = re.search(r'(-?\d+\.\d+)', line)
                    if rem_energy:
                        energies.append(float(rem_energy.group(1)))
                fp_energies.close()

                if len(energies) > 0:
                    mean_energy = 0
                    for e in energies:
                        mean_energy += e
                    mean_energies.append(mean_energy / len(energies))
                    energies.sort()
                    median_energies.append(energies[len(energies)/2])

        mean_energies.sort()
        if is_samples:
            fp.write("samples_mean_energy")
        else:
            fp.write("minima_mean_energy")
        for e in mean_energies:
            fp.write(' %.2f'% e)
        fp.write('\n')

        median_energies.sort()
        if is_samples:
            fp.write("samples_median_energy")
        else:
            fp.write("minima_median_energy")
        for e in median_energies:
            fp.write(' %.2f'% e)
        fp.write('\n')
        
    def __prepare_text_file__(self, directory, model_name, minima, samples):

        start_points = self.__get_start_points__(directory, model_name)
        fp = open('%s-overall-stats.txt' % model_name, 'w')
        for start_point in start_points:
            fp.write("start %d\n\n" % start_point)
            self.__record_info_from_all_logs__(directory, model_name, start_point, fp)
            #self.__record_info_from_all_explorer_xml__(directory, model_name, start_point)
            if minima:
                self.__record_number_of_samples__(directory, model_name, start_point, False, fp)
                self.__record_info_from_all_comparisons__(model_name, start_point, False, fp)
                self.__record_info_from_all_analysis__(model_name, start_point, False, fp)
                self.__record_info_from_all_energies__(directory, model_name, start_point, False, fp)
            if samples:
                self.__record_number_of_samples__(directory, model_name, start_point, True, fp)
                self.__record_info_from_all_comparisons__(model_name, start_point, True, fp)
                self.__record_info_from_all_analysis__(model_name, start_point, True, fp)
                self.__record_info_from_all_energies__(directory, model_name, start_point, True, fp)
            fp.write("\n\n")
        fp.close()
        

    def run(self, print_mode, directory, model_name, quench, minima, samples, analysis, statistics):

        if not analysis and not statistics:
            #1 Move and rename all output samples and minima in one output dir
            print("Rename and group output samples (and minima)")
            cmd = "%s -D \"%s/*\" -o %s/%s" % (self.__customize_name_script_path__, directory, directory, model_name)
            print(cmd)
            if not print_mode:
                os.system(cmd)

            #2 If necessary, quench samples to make minima file
            if quench:
                print("Quench samples")
                for fname in os.listdir("%s/%s" % (directory, model_name)):
                    if os.path.isfile(os.path.join("%s/%s" % (directory, model_name), fname)):
                        rem_samples_file = re.search(r'(.*)__samples.txt', fname)
                        if rem_samples_file:
                            cmd = "%s -c %s -o %s" % (self.__quencher_path__, os.path.join("%s/%s" % (directory, model_name), fname), rem_samples_file.group(1))
                            print(cmd)
                            if not print_mode:
                                os.system(cmd)

        if analysis and not statistics:
            #3 Run the analysis over the sample conformations
            if samples:
                print("Run analysis and comparisons for samples")
                cmd = "%s -r -e %s -E %s --regular-expression \".*samples\.txt\" -i %s/%s" % (self.__conformation_ensembles_analyser_script_path__, self.__analyzer_path__, self.__comparator_path__, directory, model_name)
                print(cmd)
                if not print_mode:
                    os.system(cmd)
                cmd = "mv sbl-conf-ensemble-analysis-%s sbl-conf-ensemble-analysis-%s-samples; mv sbl-conf-ensemble-comparison-%s sbl-conf-ensemble-comparison-%s-samples"  % (model_name, model_name, model_name, model_name)
                print(cmd)
                if not print_mode:
                    os.system(cmd)

            #4 Run the analysis over the minima conformations
            if minima:
                print("Run analysis and comparisons for minima")
                cmd = "%s -r -e %s -E %s --regular-expression \".*minima\.txt\" -i %s/%s" % (self.__conformation_ensembles_analyser_script_path__, self.__analyzer_path__, self.__comparator_path__, directory, model_name)
                print(cmd)
                if not print_mode:
                    os.system(cmd)
                cmd = "mv sbl-conf-ensemble-analysis-%s sbl-conf-ensemble-analysis-%s-minima; mv sbl-conf-ensemble-comparison-%s sbl-conf-ensemble-comparison-%s-minima"  % (model_name, model_name, model_name, model_name)
                print(cmd)
                if not print_mode:
                    os.system(cmd)

        if not analysis and statistics:
            #5 Make the tex stats for the samples
            if samples:
                print("Make Latex stats for samples")
                cmd = "%s -D sbl-conf-ensemble-analysis-%s-samples -C sbl-conf-ensemble-comparison-%s-samples -o %s-samples" % (self.__conformation_ensembles_stats_script_path__, model_name, model_name, model_name)
                if not print_mode:
                    os.system(cmd)

            #6 Make the tex stats for the minima
            if minima:
                print("Make Latex stats for minima")
                cmd = "%s -D sbl-conf-ensemble-analysis-%s-minima -C sbl-conf-ensemble-comparison-%s-minima -o %s-minima" % (self.__conformation_ensembles_stats_script_path__, model_name, model_name, model_name)
                print(cmd)
                if not print_mode:
                    os.system(cmd)

            #7 Make compiled statistics in plain text format for Andreea's super script
            print("Make text files for plotting script")
            #if not print_mode:
            self.__prepare_text_file__(directory, model_name, minima, samples)

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-d", "--directory", dest="directory", help="Directory containing all the runs for which the statistics are made")
parser.add_option("-m", "--model-name", dest="model_name", help="Name of the model (should be unique)")
parser.add_option("-q", "--quench", dest="quench", action="store_true", help="Use the quencher for creating minima file")
parser.add_option("-M", "--Minima", dest="minima", action="store_true", help="Run the script for minima")
parser.add_option("-S", "--Samples", dest="samples", action="store_true", help="Run the script for samples")
parser.add_option("-a", "--analysis", action="store_true", dest="analysis", help="Perform only analysis, not first step and statistics print")
parser.add_option("-s", "--statistics", action="store_true", dest="statistics", help="Perform only statistics print, not first step and analysis")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if not options.directory:
    sys.exit("Input directory is missing (option -d)")

if not options.model_name:
    sys.exit("Model name is missing (option -m)")

Landscape_explorer_analyser().run(options.print_mode, options.directory, options.model_name, options.quench, options.minima, options.samples, options.analysis, options.statistics)
"""
