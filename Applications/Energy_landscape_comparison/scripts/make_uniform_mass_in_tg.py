#! /usr/bin/python

# script to run sbl-energy-landscape-analysis and making statistics

## example for run then stats (remove option -p for running rather than printing):

#./make_uniform_mass_in_tg.py -t /proj/abs/tempdata/mols_archives/landscapes/bln/transition_graphs/top10-moveset-persistence750-for-last-5/bln69_10000samples_delta_0_5_lambda_1_001_min1__tg.xml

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

class Uniformely_weighted_transition_graph_maker:

    def run(self, tg_filename, directory):

        filename_without_extension = re.search(r'/?([^/]+)\.xml$', tg_filename).group(1)

        fp_in = open(tg_filename, "r")
        fp_out = open("%s/%s_uniformely_weighted.xml" % (directory, filename_without_extension), "w")

        nb_vertices = 0.
        for line in fp_in:
            rem_nb_vertices = re.search(r'<V>(\d+)</V>', line)
            if rem_nb_vertices:
                nb_vertices = float(rem_nb_vertices.group(1))

            rem_mass = re.search(r'<second>(.+)</second>', line)
            if rem_mass:
                fp_out.write(line.replace(rem_mass.group(1), "%.10f" % (1./nb_vertices)))
            else:
                fp_out.write(line)
            
        fp_in.close()
        fp_out.close()

    def run_over_list(self, ltg_filename, directory):

        fp = open(ltg_filename, "r")

        for line in fp:
            if re.search(r'(.+)\n', line):
                print "Doing %s..."  % re.search(r'(.+)\n', line).group(1)
                self.run(re.search(r'(.+)\n', line).group(1), directory)

        fp.close()


## Parser
#i################################################################################

parser = OptionParser()

parser.add_option("-l", "--list-transition-graphs", dest="ltg_filename", help="List of all transition graphs to convert")
parser.add_option("-t", "--transition-graph", dest="tg_filename", help="XML file containing a transition graph")
parser.add_option("-d", "--directory", dest="directory", default=".", help="Output directory")

## Main
#i################################################################################
(options, args) = parser.parse_args()

if options.tg_filename:
    tg_maker = Uniformely_weighted_transition_graph_maker()
    tg_maker.run(options.tg_filename, options.directory)

if options.ltg_filename:
    tg_maker = Uniformely_weighted_transition_graph_maker()
    tg_maker.run_over_list(options.ltg_filename, options.directory)

