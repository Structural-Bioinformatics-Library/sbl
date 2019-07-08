#!/usr/bin/env python

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import numpy as np

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

## Main class
#i###############################################################################
def sortTuple(val) :
	return val[0]

class Project:

    # all options shall be accessed as self.options.idir
    def __init__(self, options):
        self.options = options

        # Data structure reused all over the class
        self.dictionary={}


    # Input:    FILE containing the normalization data
    # Output:   PNG FILE of the normalization curve
    # Desc.:    Plot the rel. centrality curve from the normalized distribution
    def hit_vectors_cumulated_curve(self, scatter=False):

            filename = self.options.idir  + '/normalization_distribution.txt'
            tar = [];   val = []

            tar, val = np.loadtxt(filename, delimiter='\t', unpack=True)

            fig = plt.figure()
            ax = plt.subplot2grid((1,1),(0,0))

            if scatter :
                    ax.scatter(map((lambda x: self.dictionary[x]), tar), val)
            else :
                    ax.plot(map((lambda x: self.dictionary[x]), tar), val)

            plt.title('Relative centrality\n(normalization factor)')
            plt.grid()

            for label in ax.xaxis.get_ticklabels():
                    label.set_rotation(270)

            plt.subplots_adjust(bottom=0.2)

            if self.options.logscale and not scatter :
                    plt.yscale('log')

            if self.options.show :
                    plt.show()
            else :
                    filename = self.options.odir + '/hit-vectors-cumulated.png'
                    plt.savefig(filename)
                    plt.close(fig)


    # Input:    FILE containing the hit vectors
    # Output:   PNG FILE of the hit curves
    # Desc.:    Plot the hit curves from the hit vectors
    def hit_probability(self, scatter=False):

            # Input file name
            filename = self.options.idir + '/restart_distribution.txt'

            src = []; 	tar = []; 	val = []

            # Load input file
            src, tar, val = np.loadtxt(filename, delimiter='\t', unpack=True)

            # Calculate the length of a hit vector in the list
            vec_len = len(filter(lambda x: x == src[0], src))

            # Getting the target protein names to label the point in the x-axis
            tar_labels = map(lambda x : self.dictionary[x], tar[0:vec_len])


            # Plot the figure
            fig = plt.figure()
            ax = plt.subplot2grid((1,1),(0,0))

            # Get different colors for each line and put on a list
            colors = cm.rainbow(np.linspace(0, 1, len(src)/vec_len))

            for i, c in zip(range(len(src)/vec_len), colors) :
                    x = val[vec_len*i:vec_len*(i+1)]

                    if scatter :
                            ax.scatter(tar_labels, x, color=c, label=self.dictionary[src[vec_len*i]])
                    else :
                            ax.plot(tar_labels, x, color=c, label=self.dictionary[src[vec_len*i]])

            plt.title('Hit probability')
            plt.legend()
            plt.grid()

            for label in ax.xaxis.get_ticklabels():
                    label.set_rotation(270)

            plt.subplots_adjust(bottom=0.2)

            if self.options.logscale and not scatter :
                    plt.yscale('log')

            if self.options.show :
                    plt.show()
            else :
                    filename = self.options.odir + '/hit-probability-vectors.png'
                    plt.savefig(filename)
                    plt.close(fig)


    # Input:    FILE containing the hit vectors, FILE containing the normalization data, MAP protein index to protein name
    # Output:   TXT FILEs of the pairs of proteins (source, target) normalized/unnormalized, PNG FILE hit score ranking
    # Desc.:    Rank the pairs of proteins (source, target) from the hit vectors and the rel. centrality data
    def hit_ranks(self, scatter=False, output_filename=None):

            restart_distribution_filename = self.options.idir + '/restart_distribution.txt'
            src = []; 	tar = [];	val = []
            src, tar, val = np.loadtxt(restart_distribution_filename, delimiter='\t', unpack=True)

            # Normalization step
            normalization_distribution_filename = self.options.idir + '/normalization_distribution.txt'

            n_tar = [];	n_val = []

            n_tar, n_val = np.loadtxt(normalization_distribution_filename, delimiter='\t', unpack=True)

            # Creating dictionary for each target's normalization coefficient
            n_map = {}
            for i in range(len(n_tar)) :
                    n_map[n_tar[i]] = n_val[i]

            # Normalizing
            norm_val = []
            for i in range(len(tar)) :
                    norm_val.append(val[i]/n_map[tar[i]])

            # Extracting vectors size
            vec_len = len(filter(lambda x: x == src[0], src))

            # Ranking results
            triple_val_src_tar = []
            triple_norm_val_src_tar = []
            for i in range(len(src)) :
                    triple_val_src_tar.append([val[i], src[i], tar[i]])
                    triple_norm_val_src_tar.append([norm_val[i], src[i], tar[i]])
            triple_norm_val_src_tar.sort(key=sortTuple, reverse=True)
            triple_val_src_tar.sort(key=sortTuple, reverse=True)

            # Writing results to file
            rank_output_filename = self.options.odir + '/hit-probabilities-all-sorted.txt'
            outf = open(rank_output_filename, 'w')

            for i in triple_val_src_tar :
                    outf.write('%s\t%s\t%.5f\n' % (self.dictionary[i[1]], self.dictionary[i[2]], i[0]))
            outf.close()

            # Writing normalized results to file
            rank_output_filename = self.options.odir + '/hit-scores-all-sorted.txt'
            outf = open(rank_output_filename, 'w')

            y=[]
            for i in triple_norm_val_src_tar :
                    outf.write('%s\t%s\t%.5f\n' % (self.dictionary[i[1]], self.dictionary[i[2]], i[0]))
                    y.append(i[0]) # Extracting ranked values
            outf.close()

            # Plot normalized ranked scores curve
            fig = plt.figure()
            plt.plot(range(len(y)), y)
            plt.title('All hit scores\n(ranking)')
            plt.grid()

            if self.options.logscale :
                    plt.yscale('log')

            rank_output_filename = self.options.odir + '/hit-scores-all-sorted.png'

            plt.savefig(rank_output_filename)
            plt.close(fig)


    # Input:    FILE containing the hit vectors, FILE containing the normalization data
    # Output:   PNG FILE of the normalized hit curves
    # Desc.:    Plot the hit curves from the hit vectors and the rel. centrality data
    def hit_score(self, scatter=False, output_filename=None):


            restart_distribution_filename = self.options.idir + '/restart_distribution.txt'

            src = [];             tar = [];             val = []

            src, tar, val = np.loadtxt(restart_distribution_filename, delimiter='\t', unpack=True)

            # Normalization step
            normalization_distribution_filename = self.options.idir + '/normalization_distribution.txt'

            n_tar = [];             n_val = []
            n_tar, n_val = np.loadtxt(normalization_distribution_filename, delimiter='\t', unpack=True)

            # Creating dictionary for each target's normalization coefficient
            n_map = {}
            for i in range(len(n_tar)) :
                    n_map[n_tar[i]] = n_val[i]

            # Normalizing
            for i in range(len(tar)) :
                    val[i] = val[i]/n_map[tar[i]]

            # Extracting vectors size
            vec_len = len(filter(lambda x: x == src[0], src))

            # Getting the target protein names to label the point in the x-axis
            tar_labels = map(lambda x : self.dictionary[x], tar[0:vec_len])

            # Plotting figure
            fig = plt.figure()
            ax = plt.subplot2grid((1,1),(0,0))

            # Get different colors for each curve
            colors = cm.rainbow(np.linspace(0, 1, len(src)/vec_len))

            for i, c in zip(range(len(src)/vec_len), colors) :
                    x = val[vec_len*i:vec_len*(i+1)]

                    if scatter :
                            ax.scatter(tar_labels, x, color=c, label=self.dictionary[src[vec_len*i]])
                    else :
                            ax.plot(tar_labels, x, color=c, label=self.dictionary[src[vec_len*i]])

            plt.title('Hit score')
            plt.grid()
            plt.legend()

            for label in ax.xaxis.get_ticklabels():
                    label.set_rotation(270)

            plt.subplots_adjust(bottom=0.2)

            if self.options.logscale and not scatter :
                    plt.yscale('log')

            if output_filename is None :
                    output_filename = self.options.odir + '/hit-score-vectors.png'

            if self.options.show :
                    plt.show()
            else :
                    plt.savefig(output_filename)
                    plt.close(fig)

    # Input:    FILE map_protein_name_protin_index generated by sbl-ppin-gen-Markov-transition-matrix.exe
    # Output:   The dictionary
    # Desc.:    Load the map <protein index, protein name>
    def load_dictionary(self) :

            filename = self.options.idir + '/map_protein_name_idx.txt'

            # name, idx = np.loadtxt(filename, delimiter='\t', unpack=True)
            for line in open(filename, 'r').readlines():
                    n, i = line.split()
                    self.dictionary[int(i)]=n

    def run(self):
        self.load_dictionary()
        self.hit_vectors_cumulated_curve()
        self.hit_probability()
        self.hit_ranks()
        self.hit_score()

#options
#i################################################################################
parser = OptionParser()
#parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Process one file")
#parser.add_option("-a", action="store_true", dest="action", default=False, help="Performa action")

parser.add_option("-i", "--idir", dest="idir", metavar="FILE", help="Input directory")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", help="Output directory")
parser.add_option("-l", "--logscale", action="store_true", dest="logscale", default=False,  help="Boolean to plot the y-axis in log scale")

parser.add_option("-s", "--show", action="store_true", dest="show", default=False,  help="Show plots")

(options, args) = parser.parse_args()

# pass the options to the main class
proj = Project(options)
proj.run()
