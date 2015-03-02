#! /usr/bin/python

# script to run sbl-energy-landscape-comparison and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./do_run_stats.py -p -r -s -e ../src/Energy_landscape_comparison/build/sbl-energy-landscape-comparison.exe --regular-expression "bln*" -i $MOLS_ARCHIVES_REF/landscapes/bln/transition_graphs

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

class Energy_landscape_comparison_batch_maker:

    def __init__(self):

        self.batch_spec_file_name = "elc_batch_spec.txt"

    def prepare_batch_specification_file(self, executable_path):

        fp = open(self.batch_spec_file_name, "w")

        fp.write("EXECUTABLE %s\n\n" % executable_path)

        fp.write("IFO-ASSOC-RULE cartesian-product\n\n")

        fp.write("IFO transition-graph \".xml$\"\n\n")
        fp.write("IFO transition-graph \".xml$\"\n")

        fp.write("NFO v\n")
#        fp.write("NFO o\n")
        fp.write("NFO l\n")
        fp.write("NFO with-connectivity-constraints 0 1\n")
        fp.write("NFO recursion-mode coarse\n")

        fp.close()

    def make_batches(self, executable_path, regular_expression, input_directory):
        self.prepare_batch_specification_file(executable_path)
        batch = BM_Batch()
        batch.load_dataset(input_directory, regular_expression, False)
        batch.load_run_specification(self.batch_spec_file_name)

        batches = batch.split_per_NFO()
	all_batches = []
	for b in batches:
	    all_batches.extend(b.split_per_IFO())
        return all_batches
        
class Energy_landscape_comparison_runner:

    def run(self, batches, print_mode):

        for b in batches:
            print "Output directory is: %s" % b.get_output_directory()
            if print_mode:
                b.print_batch()
            else:
                b.run()

class Energy_landscape_comparison_stats_maker:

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

    def get_min_max_keys(self, dictionary):
        min_keys_dict = {}
        max_keys_dict = {}
        for key1 in sorted(dictionary.keys()):
            for key2 in sorted(dictionary[key1].keys()):
                if key1 < key2:
                    min_key1 = key1
                    min_key2 = key2
                    if dictionary[key1][key2] > dictionary[key2][key1]:
                        min_key1 = key2
                        min_key2 = key1
                    min_keys_dict[dictionary[min_key1][min_key2]] = [min_key1, min_key2]
                    max_keys_dict[dictionary[min_key2][min_key1]] = [min_key2, min_key1]

        min_keys = sorted(min_keys_dict.keys())
        max_keys = sorted(max_keys_dict.keys())
        return [min_keys_dict[max(min_keys)], max_keys_dict[min(max_keys)]]

    def get_min_med_max_ratio_keys(self, dictionary):
        keys_dict = {}
        for key1 in sorted(dictionary.keys()):
            for key2 in sorted(dictionary[key1].keys()):
                if key1 < key2:
                    min_key1 = key1
                    min_key2 = key2
                    if dictionary[key1][key2] > dictionary[key2][key1]:
                        min_key1 = key2
                        min_key2 = key1
                    keys_dict[dictionary[min_key1][min_key2]/dictionary[min_key2][min_key1]] = [min_key1, min_key2]

        keys = sorted(keys_dict.keys())
        return [keys_dict[min(keys)], keys_dict[keys[len(keys)/2]], keys_dict[max(keys)]]

    def get_min_med_max_keys(self, dictionary):
        keys_dict = {}
        for key1 in sorted(dictionary.keys()):
            for key2 in sorted(dictionary[key1].keys()):
                if key1 < key2:
                    min_key1 = key1
                    min_key2 = key2
                    keys_dict[dictionary[min_key1][min_key2]] = [min_key1, min_key2]
                    keys_dict[dictionary[min_key2][min_key1]] = [min_key2, min_key1]

        keys = sorted(keys_dict.keys())
        return [keys_dict[min(keys)], keys_dict[keys[len(keys)/2]], keys_dict[max(keys)]]

    def make_txt_table(self, fp, costs_emd, costs_emd_cc, flow_dict, caption):

        for key1 in sorted(costs_emd.keys()):
            for key2 in sorted(costs_emd[key1].keys()):
                if key1 < key2:
                    fp.write("%s %s %.2f %.2f %.2f %.2f %.2f\n" % (self.get_real_name(key1), self.get_real_name(key2), costs_emd[key1][key2], costs_emd_cc[key1][key2], costs_emd_cc[key2][key1], flow_dict[key1][key2], flow_dict[key2][key1]))

    def make_latex_table(self, fp, dictionary, caption, label):

        fp.write("\\begin{table}[H]\n")
        fp.write("\\begin{tabular}{|c|")
        for i in range(len(dictionary.keys())):
            fp.write("c|")
        fp.write("}\n")

        fp.write("\\hline\n")
        for key1 in sorted(dictionary.keys()):
            fp.write("& %s" % self.get_real_name(key1.replace("_", "\\_")))
        fp.write("\\\\\n")
        fp.write("\\hline\n")

        for key1 in sorted(dictionary.keys()):
            fp.write("%s " % self.get_real_name(key1.replace("_", "\\_")))
            for key2 in sorted(dictionary[key1].keys()):
                if dictionary[key1][key2] == "nan":
                    fp.write(" & nan ")
                else:
                    fp.write(" & %.2f " % dictionary[key1][key2])
            fp.write("\\\\\n")
            fp.write("\\hline\n")

        fp.write("\\end{tabular}\n")
        fp.write("\\caption{%s}\n" % caption)
        fp.write("\\label{tab:%s}\n" % label)
        fp.write("\\end{table}\n")

    def get_statistics_with_constraints(self, data_base):

        counts = data_base.get_rightmost_data_values_from_database("engine/stat-triples/count", int)
        if counts[0] == 0:
            print "Warning no stat-triples !"

        total_flows = data_base.get_rightmost_data_values_from_database("engine/stat-triples/item/percentage_flow", float)
        nb_edges = data_base.get_rightmost_data_values_from_database("engine/stat-triples/item/num_edges", int)[0]
        if nb_edges > 0:
            total_costs = data_base.get_rightmost_data_values_from_database("engine/stat-triples/item/total_cost", float)
            return [total_flows, total_costs]
        else:
            return [total_flows, ["nan"] ]

    def get_statistics_without_constraint(self, data_base):

        valid_connectivity_vertices = data_base.get_rightmost_data_values_from_database("*/fraction_of_valid_vertices", float)
        valid_connectivity_edges = data_base.get_rightmost_data_values_from_database("*/fraction_of_valid_edges", float)
        nb_edges = data_base.get_rightmost_data_values_from_database("engine/stat-triples/item/num_edges", int)[0]
        if nb_edges > 0:
            total_costs = data_base.get_rightmost_data_values_from_database("engine/stat-triples/item/total_cost", float)
            return [valid_connectivity_vertices, valid_connectivity_edges, total_costs]
        else:
            return [valid_connectivity_vertices, valid_connectivity_edges, ["nan"] ]

    def run(self, batches):

        vertices_dict = {}
        edges_dict = {}
        flow_dict = {}
        cost_dict = {}
        cost_cc_dict = {}

        for b in batches:
            data_base = PALSE_xml_DB()
            print b.get_output_directory()
            data_base.load_from_directory(b.get_output_directory())
            rem_min_names = re.search(r'_([^_]+_?r?\d?)__tg.*_([^_]+_?r?\d?)__tg', b.get_output_directory())
            min1 = rem_min_names.group(1)
            min2 = rem_min_names.group(2)
            rem_is_constrain_dir = re.search(r'with-connectivity-constraints1', b.get_output_directory())

            if rem_is_constrain_dir:
                [flows, costs] = self.get_statistics_with_constraints(data_base)
                if min1 in flow_dict.keys():
                    flow_dict[min1][min2] = flows[0]
                    cost_cc_dict[min1][min2] = costs[0]
                else:
                    flow_dict[min1] = {min2 : flows[0]}
                    cost_cc_dict[min1] = {min2 : costs[0]}
            else:
                connectivities = self.get_statistics_without_constraint(data_base)
                if min1 in vertices_dict.keys():
                    vertices_dict[min1][min2] = connectivities[0][0]
                    edges_dict[min1][min2] = connectivities[1][0]
                    cost_dict[min1][min2] = connectivities[2][0]
                else:
                    vertices_dict[min1] = {min2 : connectivities[0][0]}
                    edges_dict[min1] = {min2 : connectivities[1][0]}
                    cost_dict[min1] = {min2 : connectivities[2][0]}

        min_med_max_cost_keys = self.get_min_med_max_ratio_keys(cost_cc_dict)
        min_max_flow_keys = self.get_min_max_keys(flow_dict)
        min_med_max_flow_keys = self.get_min_med_max_ratio_keys(flow_dict)

        min_med_max_vcon_keys = self.get_min_med_max_keys(vertices_dict)
        min_med_max_econ_keys = self.get_min_med_max_keys(edges_dict)
                    
        print "min of vertex connectivity   : %s %s %.2f" % (self.get_real_name(min_med_max_vcon_keys[0][0]), self.get_real_name(min_med_max_vcon_keys[0][1]), vertices_dict[min_med_max_vcon_keys[0][0]][min_med_max_vcon_keys[0][1]])
        print "median of vertex connectivity: %s %s %.2f" % (self.get_real_name(min_med_max_vcon_keys[1][0]), self.get_real_name(min_med_max_vcon_keys[1][1]), vertices_dict[min_med_max_vcon_keys[1][0]][min_med_max_vcon_keys[1][1]])
        print "max of vertex connectivity   : %s %s %.2f" % (self.get_real_name(min_med_max_vcon_keys[2][0]), self.get_real_name(min_med_max_vcon_keys[2][1]), vertices_dict[min_med_max_vcon_keys[2][0]][min_med_max_vcon_keys[2][1]])
                    
        print "min of edge connectivity     : %s %s %.2f" % (self.get_real_name(min_med_max_econ_keys[0][0]), self.get_real_name(min_med_max_econ_keys[0][1]), edges_dict[min_med_max_econ_keys[0][0]][min_med_max_econ_keys[0][1]])
        print "median of edge connectivity  : %s %s %.2f" % (self.get_real_name(min_med_max_econ_keys[1][0]), self.get_real_name(min_med_max_econ_keys[1][1]), edges_dict[min_med_max_econ_keys[1][0]][min_med_max_econ_keys[1][1]])
        print "max of edge connectivity     : %s %s %.2f" % (self.get_real_name(min_med_max_econ_keys[2][0]), self.get_real_name(min_med_max_econ_keys[2][1]), edges_dict[min_med_max_econ_keys[2][0]][min_med_max_econ_keys[2][1]])
        

        print "min of costs ratio   : %s %s %.2f" % (self.get_real_name(min_med_max_cost_keys[0][0]), self.get_real_name(min_med_max_cost_keys[0][1]), cost_cc_dict[min_med_max_cost_keys[0][0]][min_med_max_cost_keys[0][1]]/cost_cc_dict[min_med_max_cost_keys[0][1]][min_med_max_cost_keys[0][0]])
        print "median of costs ratio: %s %s %.2f" % (self.get_real_name(min_med_max_cost_keys[1][0]), self.get_real_name(min_med_max_cost_keys[1][1]), cost_cc_dict[min_med_max_cost_keys[1][0]][min_med_max_cost_keys[1][1]]/cost_cc_dict[min_med_max_cost_keys[1][1]][min_med_max_cost_keys[1][0]])
        print "max of costs ratio   : %s %s %.2f" % (self.get_real_name(min_med_max_cost_keys[2][0]), self.get_real_name(min_med_max_cost_keys[2][1]), cost_cc_dict[min_med_max_cost_keys[2][0]][min_med_max_cost_keys[2][1]]/cost_cc_dict[min_med_max_cost_keys[2][1]][min_med_max_cost_keys[2][0]])

        print "min of flows ratio   : %s %s %.2f" % (self.get_real_name(min_med_max_flow_keys[0][0]), self.get_real_name(min_med_max_flow_keys[0][1]), flow_dict[min_med_max_flow_keys[0][0]][min_med_max_flow_keys[0][1]]/flow_dict[min_med_max_flow_keys[0][1]][min_med_max_flow_keys[0][0]])
        print "median of flows ratio: %s %s %.2f" % (self.get_real_name(min_med_max_flow_keys[1][0]), self.get_real_name(min_med_max_flow_keys[1][1]), flow_dict[min_med_max_flow_keys[1][0]][min_med_max_flow_keys[1][1]]/flow_dict[min_med_max_flow_keys[1][1]][min_med_max_flow_keys[1][0]])
        print "max of flows ratio   : %s %s %.2f" % (self.get_real_name(min_med_max_flow_keys[2][0]), self.get_real_name(min_med_max_flow_keys[2][1]), flow_dict[min_med_max_flow_keys[2][0]][min_med_max_flow_keys[2][1]]/flow_dict[min_med_max_flow_keys[2][1]][min_med_max_flow_keys[2][0]])

        print "min of max of flows  : %s %s %.2f" % (self.get_real_name(min_max_flow_keys[1][0]), self.get_real_name(min_max_flow_keys[1][1]), flow_dict[min_max_flow_keys[1][0]][min_max_flow_keys[1][1]])
        print "max of min of flows  : %s %s %.2f" % (self.get_real_name(min_max_flow_keys[0][0]), self.get_real_name(min_max_flow_keys[0][1]), flow_dict[min_max_flow_keys[0][0]][min_max_flow_keys[0][1]])


        ratios = []
        for key_1 in flow_dict.keys():
            for key_2 in flow_dict[key_1]:
                ratios.append(min(flow_dict[key_1][key_2], flow_dict[key_2][key_1])/max(flow_dict[key_1][key_2], flow_dict[key_2][key_1]))
        ratios.sort()
        print "min of symmetry ratio    : %.2f" % (ratios[0])
        print "median of symmetry ratio : %.2f" % (ratios[len(ratios)/2])
        print "max of symmetry ratio    : %.2f" % (ratios[-1])


        fp = open("elc.tex", "w")
        self.make_latex_table(fp, vertices_dict, "{\\bf Algorithm \\algoEMDLP: percentage of vertices of the source graph inducing a connected graph on the demand graph.} The row (resp. column) index  is that of the source (resp. demand) local minimum.", "valid-cc-vertices")
        self.make_latex_table(fp, edges_dict, "{\\bf Algorithm \\algoEMDLP: percentage of edges of the source graph inducing a connected graph on the demand graph.} The row (resp. column) index  is that of the source (resp. demand) local minimum.", "valid-cc-edges")
        self.make_latex_table(fp, flow_dict, "{\\bf Algorithm \\algoEMDCCCG: percentage of the demand satisfaction.} The row (resp. column) index  is that of the source (resp. demand) local minimum.", "emdcc-flow-satisfaction")
        self.make_latex_table(fp, cost_dict, "{\\bf Transport cost for algorithm \\algoEMDLP for runs of \\algoTRRT started near the 10 lowest local minima.} The row (resp. column) index  is that of the source (resp. demand) local minimum.", "cost-emd")
        self.make_latex_table(fp, cost_cc_dict, "{\\bf Transport cost for algorithm \\algoEMDCCCG for runs of \\algoTRRT started near the 10 lowest local minima.} The row (resp. column) index  is that of the source (resp. demand) local minimum.", "cost-emd-cc")
        fp.close()


    def run_supp(self, batches):

        vertices_dict = {}
        edges_dict = {}
        flow_dict = {}
        cost_dict = {}
        cost_cc_dict = {}

        for b in batches:
            data_base = PALSE_xml_DB()
            print b.get_output_directory()
            data_base.load_from_directory(b.get_output_directory())
            rem_min_names = re.search(r'_([^_]+_?r?\d?)__tg.*_([^_]+_?r?\d?)__tg', b.get_output_directory())
            min1 = rem_min_names.group(1)
            min2 = rem_min_names.group(2)
            rem_is_constrain_dir = re.search(r'with-connectivity-constraints1', b.get_output_directory())

            if rem_is_constrain_dir:
                [flows, costs] = self.get_statistics_with_constraints(data_base)
                if min1 in flow_dict.keys():
                    flow_dict[min1][min2] = flows[0]
                    cost_cc_dict[min1][min2] = costs[0]
                else:
                    flow_dict[min1] = {min2 : flows[0]}
                    cost_cc_dict[min1] = {min2 : costs[0]}
            else:
                connectivities = self.get_statistics_without_constraint(data_base)
                if min1 in vertices_dict.keys():
                    vertices_dict[min1][min2] = connectivities[0][0]
                    edges_dict[min1][min2] = connectivities[1][0]
                    cost_dict[min1][min2] = connectivities[2][0]
                else:
                    vertices_dict[min1] = {min2 : connectivities[0][0]}
                    edges_dict[min1] = {min2 : connectivities[1][0]}
                    cost_dict[min1] = {min2 : connectivities[2][0]}
            
        print cost_dict
        fp = open("elc-ten-moveset-correlations.txt", "w")
        self.make_txt_table(fp, cost_dict, cost_cc_dict, flow_dict, "Comparison of costs in EMD and EMD CC. The names correspond to the starting minimum of the sampling using TRRT, with our default parameters, for 10000 points.")
        fp.close()

        fp = open("elc-ten-moveset-correlations.plot", "w")
        fp.write("ifname = \"elc-ten-moveset-correlations.txt\"\n")
        fp.write("ofname = \"elc-ten-moveset-correlations.eps\"\n")
        # to avoid overlap caption / data
#        fp.write("set yrange [*:*]\n")
        fp.write("set yrange [:1.1]\n")

        fp.write("set output ofname\n")
        fp.write("set term postscript eps 18\n")

        fp.write("f(x) = m_one*x + b_one\n")
        fp.write("g(x) = m_two*x + b_two\n")
        fp.write("h(x) = m_three*x + b_three\n")

        fp.write("fit f(x) ifname using 3:4 via m_one,b_one\n")
        fp.write("fit g(x) ifname using 3:5 via m_two,b_two\n")
        fp.write("fit h(x) ifname using 4:5 via m_three,b_three\n")

        fp.write("plot ifname using 3:4 title \"EMD-LP vs EMD-CCC-G: data\", f(x) title \"EMD-LP vs EMD-CCC-G: linear fit\",\\\n")
        fp.write("     ifname using 3:5 title \"EMD-LP vs EMD-CCC-Gsym: data\", g(x) title \"EMD-LP vs EMD-CCC-Gsym: linear fit\",\\\n")
        fp.write("     ifname using 4:5 title \"EMD-CCC-G vs EMD-CCC-Gsym: data\", h(x) title \"EMD-CCC-G vs EMD-CCC-Gsym: linear fit\"\n")

        fp.write("set term x11\n")
        fp.write("replot\n")
        fp.write("pause -1\n")
        fp.close()
        os.system("gnuplot -persist 'elc-ten-moveset-correlations.plot'")
        os.system("epstopdf elc-ten-moveset-correlations.eps")


## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-r", "--run", action="store_true", dest="run_mode", help="Run mode")
parser.add_option("-p", "--print", action="store_true", dest="print_mode", help="Print instead of Running mode")
parser.add_option("-s", "--statistics", action="store_true", dest="statistics_mode", help="Statistics mode")
parser.add_option("--supp", action="store_true", dest="supp_mode", help="Supplemental statistics mode")
parser.add_option("-e", "--executable-path", dest="executable_path", default="../src/Energy_landscape_comparison/sbl-energy-landscape-comparison.exe", help="Path to the executable")
parser.add_option("--regular-expression", dest="regular_expression", default=".*.xml", help="Regular expression filtering the input files")
parser.add_option("-i", "--input-directory", dest="input_directory", default = "data", help="Input directory containing the input files")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.run_mode or options.statistics_mode or options.supp_mode:
    batch_maker = Energy_landscape_comparison_batch_maker()
    batches = batch_maker.make_batches(options.executable_path, options.regular_expression, options.input_directory)

if options.run_mode:
    runner = Energy_landscape_comparison_runner()
    runner.run(batches, options.print_mode)

if options.statistics_mode:
    stats_maker = Energy_landscape_comparison_stats_maker()
    stats_maker.run(batches)

if options.supp_mode:
    stats_maker = Energy_landscape_comparison_stats_maker()
    stats_maker.run_supp(batches)
