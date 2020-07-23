#!/usr/bin/python

import sys, getopt
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage
from scipy.cluster.hierarchy import dendrogram
import scipy.spatial.distance as ssd
from collections import defaultdict
from scipy.cluster import hierarchy
import math
#from os.path import expanduser
#home = os.path.expanduser('~')

import pdb as tk

import re
from optparse import OptionParser


#i################################################################################
# Matrix loader:
# -- Consider N trimers, whence 3N chains
# -- Input: a directory containing the result of all N(N-1)/2 pairwise comparisons
# -- Output: a matrix 3N x 3N of all distances between monomers
#i################################################################################
class Matrix_loader:
   # This is the constructor of the class
    def __init__(self, options):
        self.options = options
        #lists containing all the monomers of one state
        self.A_state = []
        self.B_state = []
        self.E_state = []
        
        # List all pdbs with symmetric structure
        self.symmetric = ['1iwg', '1oy8', '1oyd', '2i6w', '3d9b', '4cdi', '1oy6', '1oy9', '1oye', '2rdd', '4c48', '4k7q']
        
        # Get the name of the compared pdbs in the rmsd output file such as 2dr6_vs_3aoa_monomers__weighted_lrmsd.txt
        self.re_compared_pdbs = re.compile("(\w\w\w\w)(_vs_)(\w\w\w\w)(_\w*)(.txt)")


    def load_from_directory(self, directory):
        filin = open(self.options.confofile, 'r')
        lines = filin.readlines()
        for line in lines[1:-1]:
            #split line using a regular expression which is a seq. of at least one space
            aux = re.split("\s+", line.rstrip())
            # xfc check self.pdb_to_chain[ (aux[0], aux[2]) ] = aux[1]
            if aux[2] == 'A':
                self.A_state.append('%s_%s' %(aux[0], aux[1]))
            elif aux[2] == 'B':
                self.B_state.append('%s_%s' %(aux[0], aux[1]))
            if aux[2] == 'E':
                self.E_state.append('%s_%s' %(aux[0], aux[1]))

        #grab all matrices .csv of a label in its folder
        self.ofname = 'full_matrix_%s.csv' % directory[2:-1]
        all_matrices = os.listdir(directory)
        all_matrices.sort() # Not mendatory, but it is more esthetic to have the matrix in alphabetic order
        
        df = pd.DataFrame(columns=['test']) # Column 'test' created because cannot creat an empty dataframe without column (removed later)
        for matrix in all_matrices:
            filename = directory + matrix
            df2 = pd.read_csv(filename, delimiter='\t', index_col = 0)

            # Add missing rows if any
            for rowname in df2.index:
                if rowname not in df:
                    if rowname not in self.A_state and rowname not in self.B_state and rowname not in self.E_state:
                        if rowname[-1:] == 'A': # sans quoi il y a des indexes qui seront crees pour les monomeres B avec des cases vides
                            df.loc[rowname] = np.nan 
                            break
                        else:
                            break
                    else:
                        df.loc[rowname] = np.nan
                        
            # Add missing columns if any
            if df2.columns.values[0] not in df.columns.values:
                for colname in df2.columns.values:
                    if colname not in self.A_state and colname not in self.B_state and colname not in self.E_state:
                        df[colname] = np.nan
                        break
                    else:
                        df[colname] = np.nan     

            # Fill data
            for rowname in df2.index:
                for colname in df2.columns.values:
                    if colname in df.columns.values and rowname in df.index:
                        df.loc[rowname, colname] = df2.loc[rowname, colname]
                    else:
                        continue
            
        df = df.drop(['test'], axis = 1)

        # Keep only upper triangle of the matrix (necessary for dendogram algorithm)
        df = df.where(np.triu(np.ones(df.shape)).astype(np.bool))
        
        # Get symmetric matrix
        i = 0
        while i < len(df.columns.values):
            j = 0
            while j < len(df):
                if math.isnan(df.loc[df.index[i], df.columns.values[j]]) == False:
                    break
                else:
                    df.loc[df.index[i], df.columns.values[j]] = df.loc[df.index[j], df.columns.values[i]]
                j+=1
            i+=1

        # Write matrix to file
        df.to_csv(self.ofname, sep='\t')



# Clusters
# from http://www.nxn.se/valent/extract-cluster-elements-by-color-in-python
#i################################################################################
class Clusters(dict):
    # make a IPython notebook compatible HTML representation of the dictionary holding the information
    def _repr_html_(self):
        html = '<table style="border: 0;">'
        for c in self:
            hx = rgb2hex(colorConverter.to_rgb(c))
            html += '<tr style="border: 0;">' \
            '<td style="background-color: {0}; ' \
                       'border: 0;">' \
            '<code style="background-color: {0};">'.format(hx)
            html += c + '</code></td>'
            html += '<td style="border: 0"><code>'
            html += repr(self[c]) + '</code>'
            html += '</td></tr>'
        html += '</table>'
        return html


# Project
#i################################################################################
class Project:

    # This is the constructor of the class
    def __init__(self, options):
        self.symmetric = ['1iwg', '1oy8', '1oyd', '2i6w', '3d9b', '4cdi', '1oy6', '1oy9', '1oye', '2rdd', '4c48', '4k7q']
        self.sym_A = ['1iwg_A', '1oy8_A', '1oyd_A', '2i6w_A', '3d9b_A', '4cdi_A', '1oy6_A', '1oy9_A', '1oye_A', '2rdd_A', '4c48_A', '4k7q_A']
        self.bound = ['1oy8_A', '1oyd_A', '1oy6_A', '1oy9_A', '1oye_A', '3aoa_C', '3aob_C', '3aoc_C', '3aod_C', '3aod_A', '2drd_A', '2dr6_A', '4dx5_B', '4dx7_A', '4dx7_B', '3w9h_B', '4zjl_A', '4zjl_D', '5nc5_B']
        self.options = options

        self.re_correctness = re.compile("(\[')(.*)('\])")

        #lists containing all the monomers of one state
        self.A_state = []
        self.B_state = []
        self.E_state = []

        #list containing the ids corresponding to the monomers in lists X_state
        self.A_state_id = []
        self.B_state_id = []
        self.E_state_id = []

    # write 1 list per state with corresponding monomer id
    def label_id_number_in_state_list(self, new_labels):
        i = 0
        while i < len(new_labels):
            if new_labels[i][-6:] in self.A_state or new_labels[i][-9:] in self.A_state:
                self.A_state_id.append(i)
            elif new_labels[i][-6:] in self.B_state:
                self.B_state_id.append(i)
            elif new_labels[i][-6:] in self.E_state:
                self.E_state_id.append(i)
            i = i + 1

        self.A_state_id.sort()
        self.B_state_id.sort()
        self.E_state_id.sort()

    # write 1 list per state with corresponding monomer
    def load_label_state_list(self):
        # random example: in 1brc, the chain in chain config A/B/E are chains X/Y/Z
        filin = open(self.options.confofile, 'r')
        lines = filin.readlines()
        for line in lines[1:-1]:
            #split line using a regular expression which is a seq. of at least one space
            aux = re.split("\s+", line.rstrip())
            # xfc check self.pdb_to_chain[ (aux[0], aux[2]) ] = aux[1]
            if aux[2] == 'A':
                self.A_state.append('%s_%s' %(aux[0], aux[1]))
            elif aux[2] == 'B':
                self.B_state.append('%s_%s' %(aux[0], aux[1]))
            elif aux[2] == 'E':
                self.E_state.append('%s_%s' %(aux[0], aux[1]))
        for pdb in self.symmetric:
            self.A_state.append('%s_A' % pdb)

    # load the data and adjust the labels for structure whose state is known
    def load_data(self, new_labels, directory):
        self.ofname = 'full_matrix_%s.csv' % directory[2:-1]
        self.df = pd.read_csv(self.ofname, delimiter='\t', index_col = 0)
        labels = list(self.df.columns.values)
        # convert the redundant n*n square matrix form into a condensed nC2 array
        # distArray[{n choose 2}-{n-i choose 2} + (j-i-1)] is the distance between points i and j
        
        self.distArray = ssd.squareform(self.df) # not necessary anymore, because written matrix already square form
        #TODO add error check, if error matrix not square try other delimiter
        nrows,ncols = self.df.shape

        self.load_label_state_list()

        i = 0
        for i in range(0, ncols):
            label = self.df.columns.values[i]
            #print label
            if label in self.A_state:
                text = 'sA__'
                if label in self.sym_A:
                    text = 'sym_' + text
                if label in self.bound:
                    text = 'L_' + text
            elif label in self.B_state:
                text = 'sB__'
                if label in self.bound:
                    text = 'L_' + text
            elif label in self.E_state:
                text = 'sE__'
                if label in self.bound:
                    text = 'L_' + text
            new_label = text + label
            new_labels.append(new_label)

        self.df.columns = new_labels
        self.df.index = new_labels


    def get_sub_fc(self, node, state_of_monomers, BHST):
        if node.is_leaf() == True:
            node_id = hierarchy.ClusterNode.get_id(node)
            #  a set containing a singleton: the label of the leaf
            #print(state_of_monomers.items())
            #sys.exit()
            label_set = {k for k, v in state_of_monomers.items() if node_id in v}
            label_list = [k for k, v in state_of_monomers.items() if node_id in v]
            #print(node_id)
            #print(node_id)
            #print(label_set, label_list)
            #sys.exit()            
            return label_set, label_list
        else:
            # labels in the left subtree
            #pdb.set_trace()
            l_set, l_list = self.get_sub_fc(hierarchy.ClusterNode.get_left(node), state_of_monomers, BHST)

            # labels in the right subtree
            r_set, r_list = self.get_sub_fc(hierarchy.ClusterNode.get_right(node), state_of_monomers, BHST)

            # union of the 2 sets
            side_set = l_set | r_set
            print('l_list, r_list')
            print(l_list, r_list)

            node_id = hierarchy.ClusterNode.get_id(node)
            print(node_id)

            if len(side_set) == 1 and side_set != 'X':  # == the subtree is homogeneous
                side_list = l_list + r_list
                print('side')
                print(side_set, side_list)
                return side_set, side_list

            else: #elif len(side_set) == 2: # == the subtree is heterogeneous
                print('here')
                if l_set != {'X'}:
                    print('left')
                    print(BHST[list(l_set)[0]])
                    #print(list(l_set)[0])
                    BHST[list(l_set)[0]].append(l_list)
                if r_set != {'X'}:
                    print('right')
                    print(BHST[list(r_set)[0]])
                    BHST[list(r_set)[0]].append(r_list)
                n_set = {'X'} # in order to catch mixed nodes
                n_list = ['X']
                return n_set, n_list



    # build and plot the dendogram
    def run_analysis(self, new_labels, row_dendr, ltype, directory):
        row_clusters = linkage(self.distArray, method=ltype)

        rootnode, nodelist = hierarchy.to_tree(row_clusters, rd= True)

        # Finding the biggest homogeneous subtrees (BHST)
        state_of_monomers = {'A':self.A_state_id, 'B': self.B_state_id, 'E': self.E_state_id}
        BHST = {'A':[], 'B':[], 'E':[]}


        # call the following on the root
        last_set, last_list = self.get_sub_fc(rootnode, state_of_monomers, BHST)
        
        #print('toto')
        print(last_set, last_list)
        
        sys.exit()
        
        if last_set != {'X'}:
            BHST[list(last_set)[0]].append(last_list)
        #pdb.set_trace()
        
        #print('toto')
        print(BHST)
        #print(type(BHST))
        sys.exit()
        
        # Assign correctness per state: clustering is correct for a given state if: the number of BHST per state is <= 2, and if BHST/state ==2: if min(len(BHST)) <= 2
        all_correctness = []
        for key, value in BHST.iteritems():
            if len(value) == 1:
                #print('C(%s)' % key)
                all_correctness.append('C(%s)' % key)
            elif len(value) == 2:
                value.sort()
                if len(value[0]) <= 2:
                    all_correctness.append('C(%s)' % key)

        # Assigning cluster correctness:
        if len(all_correctness) == 0:
            all_correctness = ['E']
        elif len(all_correctness) == 3:
            all_correctness = ['C']


        # Make the dendro
        if ltype == 'ward':
            self.row_dendr = dendrogram(row_clusters, labels = new_labels, leaf_font_size = 6, color_threshold = 0.55*max(row_clusters[:,2]))
        else:
            self.row_dendr = dendrogram(row_clusters, labels = new_labels, leaf_font_size = 6)
        plt.tight_layout()

        dico = {"lrmsd",  "rmsdc"}
        if not directory[2:7] in dico:
            print directory[2:7] in dico
            print(directory[2:7])
            sys.exit("RMSD type unknown")

        axis_name = ''
        if directory[2:7] == 'lrmsd':
            axis_name = 'lRMSD'
        elif directory[2:7] == 'rmsdc':
            axis_name = 'RMSDc'

        dendro_title = axis_name + " of distance matrix with " + ltype + " linkage"
        plt.title(dendro_title)
        plt.ylabel(axis_name)

        # prepare output filename
        self.ofname = 'full_matrix_%s.csv' % directory[2:-1]
        ofn = self.ofname[:-4] + '_' + ltype + '.png'
        plt.savefig(ofn,  dpi=300, bbox_inches='tight')

        plt.close()

        return all_correctness

    # write correctness of every label with every linkage in a csv file
    def summarize_correctness_result_in_csv(self, correctness_all_data):
        filout = open('table_rmsd_summary.csv', 'w')
        header = ';single;average;complete;ward\n'
        filout.write(header)
        print(correctness_all_data)
        sys.exit()
        for line in correctness_all_data:
            i = 0
            while i < len(line):
                if (i+1)%2==0:
                    j = 0
                    while j < len(line[i]):
                        rem_correctness = self.re_correctness.search(str(line[i][j]))
                        result = rem_correctness.group(2)
                        if j == (len(line[i])-1):
                            filout.write('%s\n' % result)
                        else:
                            filout.write('%s;' % result)
                        j+=1
                else:
                    filout.write('%s;' %line[i])
                i = i + 1

        filout.close()


    def run(self):
        current_folder = os.listdir('.')
        #dirs= ['rmsdc_withCoils_v2']
        dirs = []

        for folder in current_folder:
            if '.' not in folder:
                dirs.append(folder)

        dirs.sort()

        correctness_all = []

        for name in dirs:
            print(name)
            # correctness_summary_of_one = ['labels in the clustering', 'SL C or E', 'AL C or E', 'CL C or E', 'WL C or E']
            correctness_summary_of_one = [name]
            directory = './%s/' % name

            # read all the small matrices generated by rmsd calculation and build matrix
#            loader = Matrix_loader(self.options)
#            loader.load_from_directory(directory)

            new_labels = []
            row_dendr = {}
            self.correctness = [name]
            

            #linkages = ['single', 'average', 'complete', 'ward']
            linkages = ['average']
            self.load_data(new_labels, directory)
            #print new_labels
            #sys.exit()
            self.label_id_number_in_state_list(new_labels)
            #self.load_data(new_labels, directory) ###

            #sys.exit()


            correctness_per_folder = []
            for linkage in linkages:
                print(linkage)
                cluster_classes = {}
                correctness_per_folder.append(self.run_analysis(new_labels, row_dendr, linkage, directory))
            correctness_summary_of_one.append(correctness_per_folder)
            correctness_all.append(correctness_summary_of_one)

        self.summarize_correctness_result_in_csv(correctness_all)


# Main
# python dendro_generator_v14.py -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/python/test/chains_conformation.csv
##================================================================================
parser = OptionParser()

#TODO add default value to arguments


# Input directory
parser.add_option("-d", "--idir", dest="idir", metavar="FILE", help="Directory containing pairwise comparisons")

# Output file .csv TODO change, take from write_matrix_v4
parser.add_option("-c", "--confofile", dest="confofile", metavar="FILE", help="Output file name, type .csv")


(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
