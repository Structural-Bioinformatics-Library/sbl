#! /usr/bin/python

# script to run sbl-energy-landscape-analysis and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./energy_vs_persistence.py -e /proj/abs/tempdata/mols_archives/landscapes/bln/oakley_wales_data/pathsample-min-all_energies.txt -p ../src/Energy_landscape_analysis/build/sbl-energy-landscape-analysis__f_all_transition_graph__landmarks___persistences.txt -t -100

import os
import pdb
import sys
import re
import rpy2.robjects as robjects
from optparse import OptionParser

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

class Energy_vs_persistence_stats_maker:


    def get_energies(self, energy_file):

        fp = open(energy_file, "r")
        energies_per_vertex = []
        for line in fp:
            rem_energy = re.search(r'(-?\d+\.?\d*)', line)
            if rem_energy:
                energies_per_vertex.append(float(rem_energy.group(1)))
        fp.close()

        return energies_per_vertex

    def get_persistences(self, persistence_file):

        fp = open(persistence_file, "r")
        vertices_per_persistence = []
        for line in fp:
            rem_persistence = re.search(r'(\d+)\s+(-?\d+\.?\d*)', line)
            if rem_persistence:
                vertices_per_persistence.append([float(rem_persistence.group(2)), int(rem_persistence.group(1))])
        fp.close()

        return vertices_per_persistence

    ##Plots energy vs persistence
    def plot_evsp(self, l1, l2, ofilename, name1='l1', name2='l2', fontsize = 16):
        #setting up R object
        rcommand1 = "postscript(\""+ofilename+"\")"
        robjects.r(rcommand1)
        robjects.r("par(ps=%d)" % fontsize)
        x_R = robjects.FloatVector(l1)
        y_R = robjects.FloatVector(l2)
        robjects.globalenv[name1] = x_R
        robjects.globalenv[name2] = y_R
        string_plot = "plot("+name1+","+name2+", pch=4)"
        robjects.r(string_plot)
        robjects.r("dev.off()")

    def run(self, energy_file, persistence_file, threshold):

        print "Load energies"
        energies_per_vertex = self.get_energies(energy_file)
        print "Load persistences"
        vertices_per_persistence = self.get_persistences(persistence_file)

        print "Saving stats"
               
        fp = open("energy_vs_persistence.txt", "w")

        energies = []
        persistences = []
        for pair in vertices_per_persistence:
            if pair[1] >= len(energies_per_vertex):
                print "Warning, index out of range found: %d" % pair[1]
            elif energies_per_vertex[pair[1]] <= float(threshold):
                fp.write("%d %.5f %.5f\n" % (pair[1]+1, pair[0], energies_per_vertex[pair[1]]))
                energies.append(energies_per_vertex[pair[1]])
                persistences.append(pair[0])

        fp.close()

        print "Plotting"
        self.plot_evsp(energies, persistences, "energy_vs_persistence.ps", "Energies", "Persistences")

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-e", "--energy-file", dest="energy_file", help="File listing the energies with first the path to the coordinates")
parser.add_option("-p", "--persistence-file", dest="persistence_file", help="File listing the minima with their persistence")
parser.add_option("-t", "--threshold", dest="threshold", help="Threshold on the energy")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.energy_file and options.persistence_file and options.threshold:
    stats_maker = Energy_vs_persistence_stats_maker()
    stats_maker.run(options.energy_file, options.persistence_file, options.threshold)

