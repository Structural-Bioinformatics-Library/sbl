#!/usr/bin/python

import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage
from scipy.cluster.hierarchy import dendrogram
import scipy.spatial.distance as ssd
from scipy.cluster import hierarchy
import matplotlib.cm as cm
import matplotlib as mpl
import re
import pdb

# Parameters for Dendogram and Matrix Loader
#i################################################################################

class Cradle_utils_dendogram_options(object):
        def __init__(self, path, cluster_file, linkage, verbose, corr_check):
            self.m_path = path           # directory containing PDB and csv files
            self.m_state_color_map_file = cluster_file
            self.m_linkage_type = linkage # for hier. clustering:  average, single, complete, ward
            self.m_verbose = verbose
            self.m_corr_check = corr_check

#i################################################################################
# Class Matrix loader
# * Input: a directory containing the result of all N(N-1)/2 pairwise comparisons
# * Output: a matrix N x N of all distances between monomers
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_utils_dendogram::Matrix_processor,
##                            Write matrix N x N of all distances between monomers from pairewise comparisons.,
##                            Write matrix N x N of all distances between monomers from pairewise comparisons
##                       }
class Matrix_processor:
   # This is the constructor of the class
    def __init__(self, directory, verbosity):
        # Get the name of the compared pdbs in the rmsd output file such as 2dr6_A_vs_3aoa_A_monomers__weighted_lrmsd.txt
        self.re_compared_pdbs = re.compile("(\w\w\w\w)(_)(\w+)(_vs_)(\w\w\w\w)(_)(\w+)(_)(_\w+)(.txt)")
        self.re_info_align = re.compile("(Weighted lRMSD )(\w+.\w+)( involving a total of )(\w+)( amino acids)")

    # from https://stackoverflow.com/questions/42908334/checking-if-a-matrix-is-symmetric-in-numpy
    # We need to do this check, because if the matrix is not symmetric, an error will occur when we will try to do en dendogram
    # Input numpy array, output boolean
    def check_symmetry(self, a, tol=1e-8):
        return np.all(np.abs(a-np.transpose(a)) < tol)


    # Load all pairwise distance matrices in order to aggregate them and store the result into the file self.ofname
    # Input : directory containing the result of all N(N-1)/2 pairwise comparisons
    # Output : a matrix N x N of all distances between monomers
    def load_from_directory(self, directory, verbosity):
        path = os.path.join(os.getcwd(), directory)
        self.ofname = '%s/full_matrix_%s.csv' % (path, directory)

        all_matrices = os.listdir(path)
        all_matrices.sort() # Not mendatory, but it is more esthetic to have the matrix in alphabetic order

        df = pd.DataFrame(columns=['test']) # Column 'test' created because cannot creat an empty dataframe without column (removed later)
        df_align = pd.DataFrame(columns=['test'])
        for matrix in all_matrices:
            filename = path + '/' + matrix
            #grab wanted info in file name
            rem = self.re_compared_pdbs.search(matrix)
            if rem:
                chains_f = rem.group(1) + rem.group(2) + rem.group(3) #pdb-id_chain-id such as 2dr6_A
                chains_g = rem.group(5) + rem.group(6) +  rem.group(7)

                #Creats missing rows and columns
                if chains_f not in df:
                    df.loc[chains_f] = np.nan
                if chains_f not in df.columns.values:
                    df[chains_f] = np.nan
                if chains_f not in df_align:
                    df_align.loc[chains_f] = np.nan
                if chains_f not in df_align.columns.values:
                    df_align[chains_f] = np.nan
                if chains_g not in df:
                    df.loc[chains_g] = np.nan
                if chains_g not in df.columns.values:
                    df[chains_g] = np.nan
                if chains_g not in df_align:
                    df_align.loc[chains_g] = np.nan
                if chains_g not in df_align.columns.values:
                    df_align[chains_g] = np.nan

                # fill tables
                filin = open(filename, 'r')
                f = filin.readlines() #read the previously computed rmsd value
                for line in f:
                    rem_2 = self.re_info_align.search(line)
                    if rem_2:
                        rmsd = rem_2.group(2)
                        align = int(rem_2.group(4)) # in order to have the size of the aligned domains
                        df.loc[chains_f, chains_g] = rmsd
                        df.loc[chains_g, chains_f] = rmsd
                        df_align.loc[chains_f, chains_g] = str(align)
                        df_align.loc[chains_g, chains_f] = str(align)

            else:
                if verbosity >= 1:
                    print('Filename eroneous: %s' % filename)


        #Write Dataframes in files
        df = df.drop(['test'], axis = 1)
        df = df.sort_index(axis=1)
        df.to_csv(self.ofname, sep='\t')
        df_align = df_align.drop(['test'], axis = 1)
        align_name = '%s/alignment-size_%s.csv' % (path, directory)
        #df_align = df_align.convert_dtypes()
        df_align.to_csv(align_name, sep='\t')
        if verbosity >= 1:
            print('Matrices %s and alignment_%s.csv dumped.' % (self.ofname, directory))

        # Make sure the dataframe is symmetric before going further
        test = df.to_numpy(dtype='float')
        test_symmetry = self.check_symmetry(test)
        if test_symmetry == False:
            print('Matrix type error: The created matrix is not symmetric. Please, check if something went wrong before proceeding.')
            sys.exit()


#i################################################################################
# Class Dendogram loader
# Input: matrix generated by Matrix_processor
# Output: dendogram stored in an image
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_utils_dendogram::Dendogram_processor,
##                            Perform hierachical clustering, draw associated dendogram and can compute correctness of clustering if asked.
##                       }
class Dendogram_processor:

    # This is the constructor of the class
    def __init__(self, cradle_utils_dendogram_options):
        #self.options = options
        self.m_options = cradle_utils_dendogram_options

        self.re_rmsd_type = re.compile("(full_matrix_)(l?)(rmsd)(c?)(_)(\w+)(.csv)")

        self.re_correctness = re.compile("(\[')(.*)('\])")

    def read_check_color_map(self):
        df = pd.read_csv(self.m_options.m_state_color_map_file, sep= ';', header = 0, index_col=False)
        if 'black' in list(df['color']): # check whether default color "black" was used by user
            print('Color setting error : You set "black" as a color for one of your cluster in the color map file (%s). As it is the default color for "no assigned cluster", choose an other color and start over again.')
            sys.exit()
        else:
            return df

    # Build a color map: for every protein chain a color name is associated. This is an optional argument which latter will be used to color labels in a dendogram
    # Input : self.color_map from self.m_options.m_state_color_map_file
    # Output : clusters {'color':[monomer index]}
    def map_defined_cluster(self):
        clusters = {}
        i = 0
        while i < len(self.color_map['color']):
            if self.color_map['color'][i] not in clusters:
                clusters[self.color_map['color'][i]] = [self.color_map['PDB'][i]]
            else:
                clusters[self.color_map['color'][i]].append(self.color_map['PDB'][i])
            i+=1
        return clusters


    # Sort monomers ids per state
    # Input : labels, state color map
    # Output : state_of_monomers_id = {'state':[monomer id within list of monomers]}
    def get_state_of_all_monomers(self, labels): #different version
        self.state_map = self.read_check_color_map()
        i = 0
        state_of_monomers_id = {}
        while i < len(labels):
            state = np.array2string(self.state_map[self.state_map['PDB']==labels[i]]['state'].values)[2:-2] # to extract only the state without "['']"
            if state not in state_of_monomers_id:
                state_of_monomers_id[state] = [i]
            else:
                state_of_monomers_id[state].append(i)
            i+=1
        return state_of_monomers_id


    # semantic of labels: A,B,E: user defined;  X: used to notify an heterogeneous subtree
    # Input : tree node, state of monomers dict
    # Output : BHST dict (Biggest homogeneous sub tree per state)
    def get_sub_fc(self, node, state_of_monomers, BHST):
        if node.is_leaf() == True:
            node_id = hierarchy.ClusterNode.get_id(node)
            # retain the label whose list of ids contains the id of node
            label_list = [k for k,v in state_of_monomers.items() if node_id in v]
            return label_list

        else:
            # labels in left and right subtrees
            #pdb.set_trace()
            l_list = self.get_sub_fc(hierarchy.ClusterNode.get_left(node), state_of_monomers, BHST)
            r_list = self.get_sub_fc(hierarchy.ClusterNode.get_right(node), state_of_monomers, BHST)

            l_set = set(l_list)
            r_set = set(r_list)

            # is the tree anchored at node homogeneous ?
            # return the concatenation of the lists of the 2 subtress
            lr_list = l_list+r_list
            lr_set = set(lr_list)

            # homogeneous subtree
            if len(lr_set) == 1:
                return lr_list

            # union if heterogeneous; let us record the homogeneous subtree if any
            else: #elif len(side_set) == 2: # == the subtree is heterogeneous
                if len(l_set)==1:
                        #msg = "adding %s  into %s" % ( l_list[0], l_list)
                        BHST[ l_list[0] ].append( l_list )
                        #BHST[ l_list[0] ] =  BHST[ l_list[0] ] + l_list
                if len(r_set)==1:
                        #BHST[ r_list[0] ] = BHST[ r_list[0] ] + r_list
                        BHST[ r_list[0] ].append( r_list )

                # return a list of >1 label, which signs a heterogeneous subtree
                return list(lr_set)

    # check correctness of a clustering
    # Input : labels and hierarchical tree
    # Output : list (all_correctness) containing correctness of the clustering
    def correctness_checker(self, labels, rootnode):
        # Finding the biggest homogeneous subtrees (BHST)
        self.state_of_monomers = self.get_state_of_all_monomers(labels) # dict with states as keys, list of monomer in that state as values

        #BHST = dict.fromkeys(self.state_of_monomers.keys(), []) # dict with states from self.state_of_monomers as keys, empty list as value
        BHST = {}

        for k in iter(self.state_of_monomers.keys()):
            BHST[k] = []

        # call the following on the root
        last_list = self.get_sub_fc(rootnode, self.state_of_monomers, BHST)

        last_set = set(last_list)
        if len(last_set) == 1:
            BHST[list(last_set)[0]].append(last_list)
        #pdb.set_trace()

        # Assign correctness per state: clustering is correct for a given state if: the number of BHST per state is <= 2, and if BHST/state ==2: if min(len(BHST)) <= 2
        all_correctness = []
        for key, value in BHST.items():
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
        return all_correctness


    # build and plot the dendogram
    # Input : linkage, distance matrix from Matrix Loader
    # Output : Dendogram and if asked, correctness table
    def run_analysis(self, ltype, name):
        self.df = pd.read_csv(name, delimiter='\t', index_col = 0)
        self.distArray = ssd.squareform(self.df)
        labels = list(self.df.columns.values)

        #Launch clustering and tree
        row_clusters = linkage(self.distArray, method=ltype)
        rootnode, nodelist = hierarchy.to_tree(row_clusters, rd= True)

        if self.m_options.m_corr_check == 'yes':
            correctness = self.correctness_checker(labels, rootnode)

        #Generate dendrogram
        self.row_dendr = dendrogram(row_clusters, labels = labels, leaf_font_size = 4, color_threshold=0, above_threshold_color="grey")  # color_threshold = 0 to avoid coloring

        #Prepare title
        rem = self.re_rmsd_type.search(name)
        if rem:
            rmsd_type = rem.group(2) + rem.group(3) + rem.group(4)
            axis_name = ''
            if rmsd_type == 'lrmsd':
                axis_name = 'lRMSD'
            elif rmsd_type == 'rmsdc':
                axis_name = 'RMSDc'
            else:
                print('RMSD type badly specified. Has to be either "lrmsd" or "rmsdc". (here: %s)' % rmsd_type)
                sys.exit()
        else:
            ('Error in file name. (%s)' % name)

        #Change titles
        dendro_title = axis_name + " of distance matrix with " + ltype + " linkage"
        plt.title(dendro_title)
        plt.ylabel(axis_name)


        if self.m_options.m_state_color_map_file != None:
            # Read color_map file
            self.color_map = self.read_check_color_map()

            # Color label for each
            cmap = cm.rainbow(np.linspace(0, 1, 10))
            hierarchy.set_link_color_palette([mpl.colors.rgb2hex(rgb[:3]) for rgb in cmap])
            self.defined_clusters = self.map_defined_cluster()
            ax = plt.gca()
            xlbls = ax.get_xmajorticklabels()
            for lbl in xlbls:
                label = lbl.get_text()
                found = False
                for key, values in self.defined_clusters.items():
                    for value in values:
                        if value in label:
                            color = key
                            found = True
                            break
                        else:
                            color = 'black'
                    if found == True:
                        break
                lbl.set_color(color)

        # prepare output filename
        ofn = self.ofname[:-4] + '_' + ltype + '.png'
        plt.savefig(ofn,  dpi=300, bbox_inches='tight')
        plt.close()
        if self.m_options.m_verbose >= 1:
            print('Dendogram %s dumped.' % ofn)

        if self.m_options.m_corr_check == 'yes':
            return correctness


    def run(self):
        path = os.path.join(os.getcwd(), self.m_options.m_path)
        self.ofname = '%s/full_matrix_%s.csv' % (path, self.m_options.m_path)
        if os.path.exists(self.ofname) == False:
            if self.m_options.m_verbose >= 1:
                print('Build aggregated matrices...')
            loader = Matrix_processor(self.m_options.m_path, self.m_options.m_verbose)
            loader.load_from_directory(self.m_options.m_path, self.m_options.m_verbose)
        else:
            print('Found a pre-existing %s. The existing file will be used.' % self.ofname)
            loader = Matrix_processor(self.m_options.m_path, self.m_options.m_verbose)
            loader.load_from_directory(self.m_options.m_path, self.m_options.m_verbose)

        if self.m_options.m_verbose >= 1:
            print('Compute %s linkage and build dendogram...' % self.m_options.m_linkage_type)
        analysis = self.run_analysis(self.m_options.m_linkage_type, self.ofname)

        if self.m_options.m_corr_check == 'yes':
            return analysis
