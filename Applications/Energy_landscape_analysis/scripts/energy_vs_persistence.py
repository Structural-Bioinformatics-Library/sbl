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

    def save(self, energy_file, vertices_per_persistence, energies_per_vertex, threshold):

        filename = ""
        fp = open(energy_file, "r")
        for line in fp:
            rem_file = re.search(r'(.+)\n', line)
            if rem_file:
                filename = rem_file.group(1)
            break

        fp.close()

        print "Loading conformations"
        conformations = []
        fp =  open(filename, "r")
        for line in fp:
            numbers = line.split()
            conformation = []
            for i in range(len(numbers)):
                if i > 0:
                    conformation.append(float(numbers[i]))
            conformations.append(conformation)
        fp.close()

        print "Saving persistent conformations + gmin"
        fp = open("persistent_conformations.txt", "w")
        conformation = conformations[0]
        fp.write("207")
        for coordinate in conformation:
            fp.write(" %.10f" % coordinate)
        fp.write("\n")
            
        for pair in vertices_per_persistence:
            if pair[1] >= len(conformations):
                print "Warning, index out of range found: %d" % pair[1]
            elif energies_per_vertex[pair[1]] <= float(threshold):
                conformation = conformations[pair[1]]
                fp.write("207")
                for coordinate in conformation:
                    fp.write(" %.10f" % coordinate)
                fp.write("\n")
        fp.close()

        print "Saving top 10 conformations"
        fp = open("top_10_conformations.txt", "w")
        #1 6 8 142 311 1974 7305 11134 12760 33250
        #for threshold at -100, over 5446 conformations, indices found at position:
        #0:     0
        #6:     1450
        #8:     3727
        #142:   2750
        #311:   164
        #1974:  157
        #7305:  245
        #11134: 173
        #12760: 1298
        #33250: 175

        #for threshold at -101, over 2596 conformations, indices found at position:
        #0:     0
        #6:     681
        #8:     1824
        #142:   1361
        #311:   49
        #1974:  46
        #7305:  84
        #11134: 52
        #12760: 595
        #33250: 53

        #for threshold at -102, over 980 conformations, indices found at position:
        #0:     0
        #6:     284
        #8:     718
        #142:   553
        #311:   9
        #1974:  8
        #7305:  21
        #11134: 11
        #12760: 240
        #33250: 12

        #for threshold at -103, over 251 conformations, indices found at position:
        #0:     0
        #6:     93
        #8:     192
        #142:   154
        #311:   2
        #1974:  1
        #7305:  7
        #11134: 3
        #12760: 80
        #33250: 4

        #for threshold at -104, over 40 conformations, indices found at position:
        #0:     0
        #6:     19      1.55007 -104.94285
        #8:     33      0.34783 -104.66559
        #142:   25      0.66741 -104.65951
        #311:   2       7.29158 -104.56203
        #1974:  1       7.42378 -104.95363
        #7305:  7       6.14098 -104.48690
        #11134: 3       7.15115 -104.89577
        #12760: 17      1.72863 -104.48697
        #33250: 4       7.10919 -104.77594
        top_10_indices = [0, 5, 7, 141, 310, 1973, 7304, 11133, 12759, 33249]
        for i in top_10_indices:
            conformation = conformations[i]
            fp.write("207")
            for coordinate in conformation:
                fp.write(" %.10f" % coordinate)
            fp.write("\n")
        fp.close()
        

    def run(self, energy_file, persistence_file, threshold, save):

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

        if save:
            self.save(energy_file, vertices_per_persistence, energies_per_vertex, threshold)

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-e", "--energy-file", dest="energy_file", help="File listing the energies with first the path to the coordinates")
parser.add_option("-p", "--persistence-file", dest="persistence_file", help="File listing the minima with their persistence")
parser.add_option("-s", "--save", dest="save", action="store_true", help="Store the coordinates of the most persistent conformations in a separate file by decreasing persistence")
parser.add_option("-t", "--threshold", dest="threshold", help="Threshold on the energy")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.energy_file and options.persistence_file and options.threshold:
    stats_maker = Energy_vs_persistence_stats_maker()
    stats_maker.run(options.energy_file, options.persistence_file, options.threshold, options.save)

