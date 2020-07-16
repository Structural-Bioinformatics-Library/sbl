#!/usr/bin/python

import sys, getopt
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
#from optparse import OptionParser

# Parameters for Dendogram and Matrix Loader
#i################################################################################

class Cradle_utils_dendogram_options(object):
        def __init__(self, path):
            self.m_path = path

#i################################################################################
# Matrix loader:
# -- Input: a directory containing the result of all N(N-1)/2 pairwise comparisons
# -- Output: a matrix N x N of all distances between monomers
#i################################################################################
class Matrix_loader:
   # This is the constructor of the class
    def __init__(self, cradle_utils_dendogram_options):
    #def __init__(self, options):
        #self.options = options
        #self.directory_path = newpath
        self.m_options = cradle_utils_dendogram_options
        self.re_directory = re.compile("(/)(l?)rmsd(w?)(_)(\w+)")
        
        # Get the name of the compared pdbs in the rmsd output file such as 2dr6_vs_3aoa_monomers__weighted_lrmsd.txt
        self.re_compared_pdbs = re.compile("(\w\w\w\w)(_)(\w+)(_vs_)(\w\w\w\w)(_)(\w+)(_)(_\w+)(.txt)")
        self.re_info_align = re.compile("(Weighted lRMSD )(\w+.\w+)( involving a total of )(\w+)( amino acids)")

    def check_symmetric(a, rtol=1e-05, atol=1e-08): #TODO does not work. We need to do this check, because if the matrix is not symmetric, an error will occur when we will try to do en dendogram
        return not False in (np.abs(a-np.transpose(a)) < tol)
        #return np.allclose(a, np.transpose(a), rtol=rtol, atol=atol)

    def load_from_directory(self, directory):
        self.ofname = 'full_matrix_%s.csv' % directory
        path = os.getcwd()
        all_matrices = os.listdir(path)
        all_matrices.sort() # Not mendatory, but it is more esthetic to have the matrix in alphabetic order
        
        df = pd.DataFrame(columns=['test']) # Column 'test' created because cannot creat an empty dataframe without column (removed later)
        df_align = pd.DataFrame(columns=['test'])
        for matrix in all_matrices:
            filename = path + '/' + matrix
            rem = self.re_compared_pdbs.search(matrix)
            if rem:
                chains_f = rem.group(3)
                chains_g = rem.group(7)
                for chain_f in chains_f:
                    chain_f_name = rem.group(1) + rem.group(2) + chain_f                
                    if chain_f_name not in df:
                        df.loc[chain_f_name] = np.nan
                    if chain_f_name not in df.columns.values:
                        df[chain_f_name] = np.nan
                    if chain_f_name not in df_align:
                        df_align.loc[chain_f_name] = np.nan
                    if chain_f_name not in df_align.columns.values:
                        df_align[chain_f_name] = np.nan
                    for chain_g in chains_g:
                        chain_g_name = rem.group(5) + rem.group(6) + chain_g
                        if chain_g_name not in df:
                            df.loc[chain_g_name] = np.nan
                        if chain_g_name not in df.columns.values:
                            df[chain_g_name] = np.nan                        
                        if chain_g_name not in df_align:
                            df_align.loc[chain_g_name] = np.nan
                        if chain_g_name not in df_align.columns.values:
                            df_align[chain_g_name] = np.nan
                        if len(rem.group(3)) == 1 and len(rem.group(7)) == 1:
                            filin = open(filename, 'r')
                            f = filin.readlines()
                            for line in f:
                                rem_2 = self.re_info_align.search(line)
                                if rem_2:
                                    rmsd = rem_2.group(2)
                                    align = int(rem_2.group(4))
                                    df.loc[chain_f_name, chain_g_name] = rmsd
                                    df.loc[chain_g_name, chain_f_name] = rmsd
                                    df_align.loc[chain_f_name, chain_g_name] = align
                                    df_align.loc[chain_g_name, chain_f_name] = align
                        else:
                            df2 = pd.read_csv(filename, delimiter='\t', index_col = 0)
                            rmsd = df2.loc[chain_g_name, chain_f_name]    
                            df.loc[chain_f_name, chain_g_name] = rmsd
                            df.loc[chain_g_name, chain_f_name] = rmsd
           
            else:           
                print('Filename eroneous: %s' % filename)

        #print df
        df = df.drop(['test'], axis = 1)
        
        df = df.sort_index(axis=1)
        df.to_csv(self.ofname, sep='\t')
        align_name = 'alignment_%s.csv' % directory #TODO do alignment file only when one chain is compared to one chain
        df_align.to_csv(align_name, sep='\t')

    


# Project
#i################################################################################
class Dendogram_loader:

    # This is the constructor of the class
    def __init__(self, cradle_utils_dendogram_options):
        #self.options = options
        self.m_options = cradle_utils_dendogram_options

    def map_defined_cluster(self):
        #df = pd.read_csv('cluster.csv', sep= ';', header = 0, index_col=False)
        df = pd.read_csv(self.options.clusterfile, sep= ';', header = 0, index_col=False)
        clusters = {}
        i = 0
        while i < len(df['cluster']):
            if df['cluster'][i] not in clusters:
                clusters[df['cluster'][i]] = [df['PDB'][i]]
            else:
                clusters[df['cluster'][i]].append(df['PDB'][i])
            i+=1
        return clusters

    # build and plot the dendogram
#    def run_analysis(self, new_labels, row_dendr, ltype, name):
    def run_analysis(self, ltype, name):
        #self.ofname = 'full_matrix_%s.csv' % name
        #self.df = pd.read_csv(self.ofname, delimiter='\t', index_col = 0)
        self.df = pd.read_csv(name, delimiter='\t', index_col = 0)
        #print self.df
        self.distArray = ssd.squareform(self.df)
        labels = list(self.df.columns.values)
        
        row_clusters = linkage(self.distArray, method=ltype)
        

        rootnode, nodelist = hierarchy.to_tree(row_clusters, rd= True)

        self.row_dendr = dendrogram(row_clusters, labels = labels, leaf_font_size = 4, color_threshold=0, above_threshold_color="grey")  # color_threshold = 0 to avoid coloring
        dico = {"lrmsd",  "rmsdc"}
        print('name: %s' % name)
        if not name[-15:-10] in dico:
            print(name[-15:-10] in dico)
            print(name[-15:-10])
            sys.exit("RMSD type unknown")

        axis_name = ''
        if name[-15:-10] == 'lrmsd':
            axis_name = 'lRMSD'
        elif name[-15:-10] == 'rmsdc':
            axis_name = 'RMSDc'

        dendro_title = axis_name + " of distance matrix with " + ltype + " linkage"
        plt.title(dendro_title)
        plt.ylabel(axis_name)
        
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
        self.ofname = 'full_matrix_%s.csv' % name
        ofn = self.ofname[:-4] + '_' + ltype + '.png'
        plt.savefig(ofn,  dpi=300, bbox_inches='tight')

        plt.close()


    def run(self):
        loader = Matrix_loader(self.m_options.m_path)
        loader.load_from_directory(self.m_options.m_path)
        sys.exit()
        
        dirs = next(os.walk(self.options.idir))[1] #list all the directories containing pairwise comparisons
        #print dirs
        #sys.exit()
        for filename in os.listdir('.'):
            if '-4.csv' in filename:            
                #print('yes')
                linkages = ['average']
            #linkages = ['single', 'average', 'complete', 'ward'] #TODO make the user choose? or always generate all?
                for linkage in linkages:
                    self.run_analysis(linkage, filename)
            else:
                print(filename)

#  python dendro_generator.py -d /run/media/msimsir/Team_311/vacances/post-review/v2/results/
##================================================================================
#parser = OptionParser()

#TODO add default value to arguments

#parser.add_option("-c", "--clusterfile", dest="clusterfile", metavar="FILE", help="Output file name, type .csv") #TODO optional

#TODO option linkage to choose the linkage method

# Input directory
#parser.add_option("-d", "--idir", dest="idir", metavar="FILE", help="Directory containing pairwise comparisons")

#(options, args) = parser.parse_args()

#proj = Dendogram_loader(options)

#proj.run()
