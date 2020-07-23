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
        
        self.re_correctness = re.compile("(\[')(.*)('\])")

    def read_check_color_map(self):
        df = pd.read_csv(self.m_options.m_state_color_map_file, sep= ';', header = 0, index_col=False)
        if 'black' in list(df['color']): # check whether default color "black" was used by user
            print('Color setting error : You set "black" as a color for one of your cluster in the color map file (%s). As it is the default color for "no assigned cluster", choose an other color and start over again.')
            sys.exit()
        else:
            return df
        
    # Build a color map: for every protein chain a color name is associated. This is an optional argument which latter will be used to color labels in a dendogram
    def map_defined_cluster(self): #TODO fuze this and the next function
        clusters = {}
        i = 0
        while i < len(self.color_map['color']):
            if self.color_map['color'][i] not in clusters:
                clusters[self.color_map['color'][i]] = [self.color_map['PDB'][i]]
            else:
                clusters[self.color_map['color'][i]].append(self.color_map['PDB'][i])
            i+=1
        return clusters


    def get_state_of_all_monomers(self, labels): #different version
        #print(labels)
        #sys.exit()
        self.state_map = self.read_check_color_map()
        #print(self.state_map['PDB'])
        #sys.exit()
        i = 0
        state_of_monomers_id = {}
        while i < len(labels):
            state = np.array2string(self.state_map[self.state_map['PDB']==labels[i]]['state'].values)[2:-2] # to extract only the state without "['']"
            if state not in state_of_monomers_id:
                state_of_monomers_id[state] = [i]
            else:
                state_of_monomers_id[state].append(i)
            #if self.state_map['state'][i] not in state_of_monomers_id:
                #state_of_monomers_id[self.state_map['state'][i]] = [i]
            #else:
                #state_of_monomers_id[self.state_map['state'][i]].append(i)
            i+=1
        return state_of_monomers_id


#    def get_state_of_all_monomers(self): #different version
#        self.state_map = self.read_check_color_map()
#        state_of_monomers = {}
#        i = 0
#        while i < len(self.state_map['state']):
#            if self.state_map['state'][i] not in state_of_monomers:
#                state_of_monomers[self.state_map['state'][i]] = [self.state_map['PDB'][i]]
#            else:
#                state_of_monomers[self.state_map['state'][i]].append(self.state_map['PDB'][i])
#            i+=1
#        return state_of_monomers


    def get_sub_fc(self, node, state_of_monomers, BHST):
        if node.is_leaf() == True:
            node_id = hierarchy.ClusterNode.get_id(node)
            #  a set containing a singleton: the label of the leaf
            #label_set = {k for k, v in state_of_monomers.items() if node_id in v}
            label_set = set(k for k, v in state_of_monomers.items() if node_id in v)
            label_list = [k for k, v in state_of_monomers.items() if node_id in v]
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
    def run_analysis(self, ltype, name):
        self.df = pd.read_csv(name, delimiter='\t', index_col = 0)
        self.distArray = ssd.squareform(self.df)
        labels = list(self.df.columns.values)


        #Launch clustering and tree
        row_clusters = linkage(self.distArray, method=ltype)
        rootnode, nodelist = hierarchy.to_tree(row_clusters, rd= True)
        
        # Finding the biggest homogeneous subtrees (BHST)
        self.state_of_monomers = self.get_state_of_all_monomers(labels) # dict with states as keys, list of monomer in that state as values

        BHST = dict.fromkeys(self.state_of_monomers.keys(), []) # dict with states from self.state_of_monomers as keys, empty list as value

        # call the following on the root
        last_set, last_list = self.get_sub_fc(rootnode, self.state_of_monomers, BHST)
        print(last_set, last_list)
        
        sys.exit()
        
        if last_set != {'X'}:
            BHST[list(last_set)[0]].append(last_list)
        #pdb.set_trace()
        print(BHST)
        sys.exit()
        # Assign correctness per state: clustering is correct for a given state if: the number of BHST per state is <= 2, and if BHST/state ==2: if min(len(BHST)) <= 2
        all_correctness = []
        for key, value in BHST.items():
            if len(value) == 1:
                print('C(%s)' % key)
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
        
        return all_correctness
    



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

        correctness_summary_of_one = [self.m_options.m_path]
        
        #correctness_per_folder = []
        #correctness_all = []

        if self.m_options.m_verbose >= 1:
            print('Compute %s linkage and build dendogram...' % self.m_options.m_linkage_type)
        correctness = self.run_analysis(self.m_options.m_linkage_type, self.ofname)

        #correctness_summary_of_one.append(correctness_per_folder)
        #correctness_all.append(correctness_summary_of_one)

        return correctness
        #self.summarize_correctness_result_in_csv(correctness_all)
