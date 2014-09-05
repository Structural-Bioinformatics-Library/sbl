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

    def get_trunkated_filename(self, filename, directory):

        trunkated_filename_stem = re.search(r'/?([^/]+)\.[^\.]+$', filename).group(1)
        trunkated_filename_extension = re.search(r'/?([^/]+)\.([^\.]+)$', filename).group(2)
        return "%s/%s_trunkated.%s" % (directory, trunkated_filename_stem, trunkated_filename_extension)

    def get_trunkated_filenames(self, conformations_filename, energies_filename, directory):

        return [self.get_trunkated_filename(conformations_filename, directory), self.get_trunkated_filename(energies_filename, directory)]

    def load_minima_energies(self, minima_filename):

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
        print "%d minima energies loaded" % len(minima_energies)

        return [minima_energies, filename]

    def load_minima_conformations(self, minima_filename):

        print "Loading minima conformations"
        minima = []
        fp =  open(minima_filename, "r")
        for line in fp:
            numbers = line.split()
            conformation = []
            for i in range(len(numbers)):
                if i > 0:
                    conformation.append(float(numbers[i]))
            minima.append(conformation)
        fp.close()
        print "%d minima conformations loaded" % len(minima)

        return minima

    def load_transition_energies(self, transition_filename, minima_energies):

        print "Loading transition states energies"
        filename = ""
        transitions_energies = []
        transitions_minima = []
        maximum = -1
        fp = open(transition_filename, "r")
        for line in fp:
            rem_indices_energy = re.search(r'(\d+)\s+(\d+)\s+(-?\d+\.?\d*)\n', line)
            if rem_indices_energy:
                min1 = int(rem_indices_energy.group(1))
                min2 = int(rem_indices_energy.group(2))
                if min1 > maximum:
                    maximum = min1
                if min2 > maximum:
                    maximum = min2
                e = float(rem_indices_energy.group(3))
                transitions_minima.append([min1, min2])
                transitions_energies.append(e)
                if minima_energies[min1] > e:
                    print "Warning: minimum has a higher energy than transition ! %d %.5f > %.5f" % (min1, minima_energies[min1], e)
                if minima_energies[min2] > e:
                    print "Warning: minimum has a higher energy than transition ! %d %.5f > %.5f" % (min2, minima_energies[min2], e)
            elif filename == "":
                rem_file = re.search(r'(.+)\n', line)
                if rem_file:
                    filename = rem_file.group(1)
        fp.close()
        print "%d transition energies loaded" % len(transitions_energies)
        print "maximum index is: %d" % maximum
        return [transitions_energies, transitions_minima, filename]


    def load_transition_conformations(self, transition_filename):

        print "Loading transition conformations"
        transitions = []
        fp =  open(transition_filename, "r")
        for line in fp:
            numbers = line.split()
            conformation = []
            for i in range(len(numbers)):
                if i > 0:
                    conformation.append(float(numbers[i]))
            transitions.append(conformation)
        fp.close()
        print "%d transition conformations loaded" % len(transitions)

    def save_trunkated_minima(self, minima_energies, minima, energy_threshold, minima_filename, minma_energies_filename):

        print "Saving trunkated minima"
        fp_conformations = open(minima_filename, "w")
        fp_energies = open(minima_energies_filename, "w")
        fp_energies.write("%s\n" % minima_filename)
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

        return new_indices


    def save_trunkated_transitions(self, transitions_energies, transitions_minima, transitions, new_indices, energy_threshold, transition_filename, transitions_energies_filename):

        print "Saving trunkated transitions"
        fp_conformations = open(new_transition_filename, "w")
        fp_energies = open(new_transitions_energies_filename, "w")
        fp_energies.write("%s\n" % new_transition_filename)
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

    def run(self, minima_energies_filename, transitions_energies_filename, energy_threshold, directory):
  
        [minima_energies, minima_filename] = self.load_minima_energies(minima_energies_filename)
        minima = self.load_minima_conformations(minima_filename)

        [transitions_energies, transitions_minima, transition_filename] = self.load_transition_energies(transitions_energies_filename, minima_energies)
        transitions = self.load_transition_conformations(transition_filename)
            
        [new_minima_filename, new_minima_energies_filename] = self.get_trunkated_filenames(minma_filename, minima_energies_filename, directory)
        [new_transition_filename, new_transitions_energies_filename] = self.get_trunkated_filenames(transition_filename, transitions_energies_filename, directory)

        #here, before, remove the minima with no incident transitions
        new_indices = self.save_trunkated_minima(minima_energies, minima, energy_threshold, new_minima_filename, new_minima_energies_filename)
        self.save_trunkated_transitions(transitions_energies, transitions_minima, transitions, new_indices, energy_threshold, new_transition_filename, new_transitions_energies_filename)

## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-m", "--minima", dest="minima_filename", help="txt file listing the minima energies, with first the path to the coordinates of the minima")
parser.add_option("-t", "--transition-states", dest="transition_filename", help="txt file listing the transition states energies, with first the path to the coordinates of the transition states")
parser.add_option("-e", "--energy-threshold", dest="energy_threshold", help="Threshold on the energy: only lower energies remain in the TG")
parser.add_option("-d", "--directory", dest="directory", default=".", help="Output directory")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.minima_filename and options.transition_filename and options.energy_threshold:
    tg_maker = Trunkated_transition_graph_maker()
    tg_maker.run(options.minima_filename, options.transition_filename, float(options.energy_threshold), options.directory)


