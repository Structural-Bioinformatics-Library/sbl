#! /usr/bin/python

# script to run sbl-energy-landscape-analysis and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./make_trunkated_tg.py -m $MOLS_ARCHIVES_REF/landscapes/bln/oakley_wales_data/pathsample-min-all_energies.txt -t $MOLS_ARCHIVES_REF/landscapes/bln/oakley_wales_data/pathsample-ts-all_energies.txt -e -97 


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

class Trunkated_transition_graph_maker:

    def run(self, minima_filename, transitions_filename, energy_threshold, directory):

        new_minima_stem = re.search(r'/?([^/]+)\.[^\.]+$', minima_filename).group(1)
        new_minima_extension = re.search(r'/?([^/]+)\.([^\.]+)$', minima_filename).group(2)
        new_minima_energies_filename = "%s/%s_trunkated.%s" % (directory, new_minima_stem, new_minima_extension)

        new_transitions_stem = re.search(r'/?([^/]+)\.[^\.]+$', transitions_filename).group(1)
        new_transitions_extension = re.search(r'/?([^/]+)\.([^\.]+)$', transitions_filename).group(2)
        new_transitions_energies_filename = "%s/%s_trunkated.%s" % (directory, new_transitions_stem, new_transitions_extension)

        print "Loading minima energies"
        filename = ""
        minima_energies = []
        fp = open(minima_filename, "r")
        for line in fp:
            rem_energy = re.search(r'(-?\d+\.?\d*)\n', line)
            if rem_energy:
                minima_energies.append(float(rem_energy.group(1)))
            elif filename == "":
                rem_file = re.search(r'(.+)\n', line)
                if rem_file:
                    filename = rem_file.group(1)
        fp.close()

        new_minima_stem = re.search(r'/?([^/]+)\.[^\.]+$', filename).group(1)
        new_minima_extension = re.search(r'/?([^/]+)\.([^\.]+)$', filename).group(2)
        new_minima_filename = "%s/%s_trunkated.%s" % (directory, new_minima_stem, new_minima_extension)
        

        print "Loading minima conformations"
        minima = []
        fp =  open(filename, "r")
        for line in fp:
            numbers = line.split()
            conformation = []
            for i in range(len(numbers)):
                if i > 0:
                    conformation.append(float(numbers[i]))
            minima.append(conformation)
        fp.close()

        print "Loading transition states energies"
        filename = ""
        transitions_energies = []
        transitions_minima = []
        fp = open(transitions_filename, "r")
        for line in fp:
            rem_indices_energy = re.search(r'(\d+)\s+(\d+)\s+(-?\d+\.?\d*)\n', line)
            if rem_indices_energy:
                transitions_minima.append([int(rem_indices_energy.group(1)), int(rem_indices_energy.group(2))])
                transitions_energies.append(float(rem_indices_energy.group(3)))
            elif filename == "":
                rem_file = re.search(r'(.+)\n', line)
                if rem_file:
                    filename = rem_file.group(1)
        fp.close()

        new_transitions_stem = re.search(r'/?([^/]+)\.[^\.]+$', filename).group(1)
        new_transitions_extension = re.search(r'/?([^/]+)\.([^\.]+)$', filename).group(2)
        new_transitions_filename = "%s/%s_trunkated.%s" % (directory, new_transitions_stem, new_transitions_extension)

        print "Loading transition conformations"
        transitions = []
        fp =  open(filename, "r")
        for line in fp:
            numbers = line.split()
            conformation = []
            for i in range(len(numbers)):
                if i > 0:
                    conformation.append(float(numbers[i]))
            transitions.append(conformation)
        fp.close()

        print "Saving trunkated minima"
        fp_conformations = open(new_minima_filename, "w")
        fp_energies = open(new_minima_energies_filename, "w")
        fp_energies.write("%s\n" % new_minima_filename)
        new_indices = {}
        index = 0
        for i in range(len(minima)):
            if minima_energies[i] <= energy_threshold:
                new_indices[i] = index;
                index += 1
                fp_conformations.write("207")
                for x in minima[i]:
                    fp_conformations.write(" %.10f" % x)
                fp_conformations.write("\n")
                fp_energies.write("%.10f\n" % minima_energies[i])
        fp_conformations.close()
        fp_energies.close()
            
        print "Saving trunkated transitions"
        fp_conformations = open(new_transitions_filename, "w")
        fp_energies = open(new_transitions_energies_filename, "w")
        fp_energies.write("%s\n" % new_transitions_filename)
        for i in range(len(transitions)):
            if transitions_energies[i] <= energy_threshold:
                if minima_energies[transitions_minima[i][0]] > energy_threshold:
                    print "Warning: minimum has a higher energy than transition ! %d %.5f > %.5f" % (transitions_minima[i][0], minima_energies[transitions_minima[i][0]], transitions_energies[i])
                elif minima_energies[transitions_minima[i][1]] > energy_threshold:
                    print "Warning: minimum has a higher energy than transition ! %d %.5f > %.5f" % (transitions_minima[i][1], minima_energies[transitions_minima[i][1]], transitions_energies[i])
                else:
                    fp_energies.write("%d %d %.10f\n" % (new_indices[transitions_minima[i][0]], new_indices[transitions_minima[i][1]], transitions_energies[i]))
                    fp_conformations.write("207")
                    for x in transitions[i]:
                        fp_conformations.write(" %.10f" % x)
                    fp_conformations.write("\n")
        fp_conformations.close()
        fp_energies.close()

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-m", "--minima", dest="minima_filename", help="txt file listing the minima energies, with first the path to the coordinates of the minima")
parser.add_option("-t", "--transition-states", dest="transitions_filename", help="txt file listing the transition states energies, with first the path to the coordinates of the transition states")
parser.add_option("-e", "--energy-threshold", dest="energy_threshold", help="Threshold on the energy: only lower energies remain in the TG")
parser.add_option("-d", "--directory", dest="directory", default=".", help="Output directory")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.minima_filename and options.transitions_filename and options.energy_threshold:
    tg_maker = Trunkated_transition_graph_maker()
    tg_maker.run(options.minima_filename, options.transitions_filename, float(options.energy_threshold), options.directory)


