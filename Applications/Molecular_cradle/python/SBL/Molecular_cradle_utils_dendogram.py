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


# Parameters for Dendogram and Matrix Loader
#i################################################################################

class Cradle_utils_dendogram_options(object):
        def __init__(self, path, cluster_file, linkage, verbose):
            self.m_path = path           # directory containing PDB and csv files
            self.m_state_color_map_file = cluster_file
            self.m_linkage_type = linkage # for hier. clustering:  average, single, complete, ward
            self.m_verbose = verbose

#i################################################################################
# Class Matrix loader
# * Input: a directory containing the result of all N(N-1)/2 pairwise comparisons
# * Output: a matrix N x N of all distances between monomers
#i################################################################################
class Matrix_loader:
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
                        df_align.loc[chains_f, chains_g] = align
                        df_align.loc[chains_g, chains_f] = align

            else:
                if verbosity >= 1:
                    print('Filename eroneous: %s' % filename)


        #Write Dataframes in files
        df = df.drop(['test'], axis = 1)
        df = df.sort_index(axis=1)
        df.to_csv(self.ofname, sep='\t')
        df_align = df_align.drop(['test'], axis = 1)
        align_name = '%s/alignment-size_%s.csv' % (path, directory)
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
# Input: matrix generated by Matrix_loader
# Output: dendogram stored in an image
#i################################################################################
class Dendogram_loader:

    # This is the constructor of the class
    def __init__(self, cradle_utils_dendogram_options):
        #self.options = options
        self.m_options = cradle_utils_dendogram_options

        self.re_rmsd_type = re.compile("(full_matrix_)(l?)(rmsd)(w?)(_)(\w+)(.csv)")

    def read_check_color_map(self):
        df = pd.read_csv(self.m_options.m_state_color_map_file, sep= ';', header = 0, index_col=False)
        if 'black' in list(df['color']): # check whether default color "black" was used by user
            print('Color setting error : You set "black" as a color for one of your cluster in the color map file (%s). As it is the default color for "no assigned cluster", choose an other color and start over again.')
            sys.exit()
        else:
            return df
        
    # Build a color map: for every protein chain a color name is associated. This is an optional argument which latter will be used to color labels in a dendogram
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

    # build and plot the dendogram
    def run_analysis(self, ltype, name):
        self.df = pd.read_csv(name, delimiter='\t', index_col = 0)
        self.distArray = ssd.squareform(self.df)
        labels = list(self.df.columns.values)

        #Launch clustering and tree
        row_clusters = linkage(self.distArray, method=ltype)
        rootnode, nodelist = hierarchy.to_tree(row_clusters, rd= True)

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


    def run(self):
        path = os.path.join(os.getcwd(), self.m_options.m_path)
        self.ofname = '%s/full_matrix_%s.csv' % (path, self.m_options.m_path)
        if os.path.exists(self.ofname) == False:
            if self.m_options.m_verbose >= 1:
                print('Build aggregated matrices...')
            loader = Matrix_loader(self.m_options.m_path, self.m_options.m_verbose)
            loader.load_from_directory(self.m_options.m_path, self.m_options.m_verbose)
        else:
            print('Found a pre-existing %s. The existing file will be used.' % self.ofname)
            loader = Matrix_loader(self.m_options.m_path, self.m_options.m_verbose)
            loader.load_from_directory(self.m_options.m_path, self.m_options.m_verbose)

        if self.m_options.m_verbose >= 1:
            print('Compute %s linkage and build dendogram...' % self.m_options.m_linkage_type)
        self.run_analysis(self.m_options.m_linkage_type, self.ofname)
