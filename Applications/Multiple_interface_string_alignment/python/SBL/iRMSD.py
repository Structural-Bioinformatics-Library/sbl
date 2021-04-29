#!/usr/bin/python33

import re
import sys
import pdb
import argparse as ap
import os
import itertools
import math
import shutil
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sn
from scipy.spatial.distance import squareform
from scipy.cluster import hierarchy
from collections import defaultdict
import subprocess


from subprocess import Popen, PIPE


from Bio.PDB import *

####################################################################
# inspired from https://biopython3.org/DIST/docs/api/Bio.PDB.Dice-pysrc.html#ChainSelector
# To filter the atoms from the new .pdb file

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL:: Multiple_interface_string_alignment::ResSelector,
##                            Filter only the residues at the interface.,
##                            Returns 1 if the residue is accepted and 0 otherwise.
##                       }

#                            Allow to select only the wanted residues (those in shared_interface_resids) from the wanted chain (MISA_id)
#                            Input parameters:
#                              - MISA_id (str) (example : 'rbd')
#                              - shared_interface_resids (list of int) List of the indexes from the residues at the interface (example : [417, 420 ...]

class ResSelector:
    ## \name Constructions
    ## @{
    
    ## Initialize the constraints 
    def __init__(self, MISA_id, shared_interface_resids):
        self.MISA_id = MISA_id # 'A'
        self.shared_interface_resids = shared_interface_resids # [417, 455, ... ]
    
    ## Constraint on the model
    def accept_model(self, model):
        """No constraint on the model"""
        return 1

    ## MISA of the chain has to match the MISA id
    def accept_chain(self, chain):
        """Verify if chain match the MISA_id"""
        if chain.get_id() == self.MISA_id:
            return 1
        else:
            return 0

    ## Residue index has to be part of the shared residues at the interface
    def accept_residue(self, residue):
        """Verify if a residue sequence is in the interface"""
        if residue.get_id() in self.shared_interface_resids:
            return 1
        else:
            return 0

    ## No constraint on the atom
    def accept_atom(self, atom):
        return 1
    
    ## @}   
    
###################################$$$$$$$$$$$$$$$$$$$$$$$$$$$$$####
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL:: Multiple_interface_string_alignment::Plot_tools,
##                            Plotting tools for the iRMSD.,
##                            Helper methods to create and record the dendrograms and the heatmaps.
##                       }

#                            Main input parameters:
#                              - verbose (int) verbosity parameter
#                              - full_matrix denotes a n x n matrix. For the plot_dendrogram method, it has to be positive, with zeros on the diagonal.
#                              - odir (str) : output directory, where to record the figures.
#                              - method : any of scipy hierarchical clustering method, default is 'average'
class Plot_tools:

    ## \name Internal Methods 
    ## @{

    
    ## Default method to plot a dendrogram from a distance matrix
    @staticmethod
    def plot_dendrogram(self, title, full_matrix, labels, odir, verbose, method='average', xlabel='x', ylabel='y'):
        title = title.split(" ")[0] # Only keep the first word from title
        # Plot the dendrogram
        reduced_distance_matrix = squareform(full_matrix)
        clustered_rmsd = hierarchy.linkage(reduced_distance_matrix, method=method)
        plt.clf()
        dn = hierarchy.dendrogram(clustered_rmsd,labels = list(labels), above_threshold_color = 'k')
        ax = plt.gca()
        ax.set_xticklabels(ax.get_xticklabels(),rotation='60')
        # Print the distance for each merging
        for i, d in zip(dn['icoord'], dn['dcoord']):
                x = 0.5 * sum(i[1:3])
                y = d[1]
                plt.plot(x, y, 'r+')
                plt.annotate("%.3g" % y, (x, y), xytext=(0, -8), textcoords='offset points', va='top', ha='center')

        plt.title('Hierarchical clustering for %s with the %s method' % (title, method))
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
        filename_pdf = '%s/hierarchical-clustering-%s-method-%s.pdf' % (odir, title, method)
        plt.savefig(filename_pdf, format='pdf', bbox_inches='tight')
        plt.close()
        if verbose in [2,3]:
            print('Created %s/hierarchical-clustering-%s-method-%s.pdf' % (odir, title, method))


    ## Default method to plot a heatmap from a matrix
    @staticmethod
    def record_matrix_as_heatmap(title, full_matrix, labels, odir, verbose, fmt='.2f'):
        title = title.split(" ")[0]
        plt.figure(figsize = (len(full_matrix),math.ceil(len(full_matrix)/4)))
        plt.title(title)
        sn.heatmap(full_matrix, xticklabels=labels, yticklabels=labels, annot=True, fmt=fmt, linewidths=.5)
        filename_pdf = '%s/%s.pdf' % (odir, title)
        plt.savefig(filename_pdf, bbox_inches='tight')
        plt.close()
        if verbose in [2,3]:
            print('Created %s/%s.pdf' % (odir, title))

    ## Return the pdb id associated to the path to a PDB file
    # 'toto/tata/6vsb.pdb' -> '6vsb'
    @staticmethod
    def path2id(filename):
        return filename.split("/")[-1].split('.')[0]
    
    ## @}

####################################################################

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL:: Multiple_interface_string_alignment::Extract_shared_PDB_interface,
##                            Creates a PDB file with the interface atoms shared by each chain of the pair.,
##                            It allows to define a one to one mapping between the atoms of the two chains in order to compute their iRMSD.
##                       }

#                            Input parameters:
#                              - MISA (Multiple_interface_string_alignment.MISA_id_group_processor) Gathering of all the homologous chains, corresponding to one MISA_id
#                              - rdir (str) : directory where to create the new pdb files
#                              - verbose (int) : verbosity parameter
#                            Output:
#                              - PDB files in the repository rdir
class Extract_shared_PDB_interface:
    
    ## \name Constructions
    ## @{
    
    ## Initialize the parser and create the output directory
    def __init__(self, MISA, rdir, pair_of_chains, verbose):
        self.MISA            = MISA
        self.rdir            = rdir
        self.rfdir           = "%s/pdb-files" % rdir
        self.pair_of_chains = pair_of_chains # [chain_name_1, chain_name_2] for which we will compute the lRMSD
        for dirs in [self.rdir, self.rfdir]:
            if not os.path.exists(dirs): os.system("mkdir %s" % dirs)
        self.p               = PDBParser(PERMISSIVE=1,QUIET=True)
        self.verbose         = verbose
        
        
    ## Create one pdb file with the old numbering
    def write_interface_PDB_file(self, chain_name, shared_interface_resids):
        parser    = PDBParser(QUIET=True,PERMISSIVE=True)
        structure = parser.get_structure('struct', self.MISA.header['pdbfile'][chain_name])
        sel       = ResSelector(self.MISA.header['chain'][chain_name], shared_interface_resids[chain_name])
        ofile     = "%s/old-%s-%s.pdb" % (self.rfdir, self.MISA.header['chain'][chain_name], self.MISA.header['pdbid'][chain_name] )
        io        = PDBIO()
        io.set_structure(structure)
        io.save(ofile, sel)
        if self.verbose in [2,3]:
            print('Created %s' %ofile)
        return ofile
        
        
    ## Renumber the residues from a PDB file by associating to each resid its new index according to the mapping
    def renumber_interface_PDB_file(self, chain_name, ofile):
        new_lines = []
        with open(ofile, 'r') as old_pdbfile:
            lines = old_pdbfile.readlines()
            for line in lines:
                # line = ATOM      1  N   GLY C 403     148.315 173.138 120.761  1.00212.11           N 
                try:
                    parsed_line = re.findall("(^ATOM\s+\d+\s+\w+\s+\w+\s+\w\s+)(\d+)([\w\s])(\s+[\d\.\s\w\-]+)", line)
                    if parsed_line: # If it's a valid line, and for example not a terminaison line, beginning by TER
                        new_resid   = self.MISA.residue_mapping.old2new[chain_name][(' ', int(parsed_line[0][1]), parsed_line[0][2])]
                        new_line    = parsed_line[0][0] + str(new_resid[1]) + str(new_resid[2]) + parsed_line[0][3]
                        new_lines.append(new_line)
                except:
                    pdb.set_trace()
        new_ofile = "/".join(ofile.split("/")[:-1]) + "/" + ofile.split("/")[-1].split("old-")[1]
        if self.verbose in [1, 3]:
            print('Created %s' % new_ofile)
        with open(new_ofile, 'w') as new_pdbfile:
            new_pdbfile.write("".join(new_lines))
        return new_ofile
        
                
    ## Create all the PDB files
    def create_pdb_files(self):
        if self.verbose in [1,3]:
            print('Creating new pdb files for the computing of the iRMSD')
        shared_interface_resids = self.filter_shared_interface()
        pair_of_files           = []
        for chain_name in self.pair_of_chains:
            ofile     = self.write_interface_PDB_file(chain_name, shared_interface_resids)
            new_ofile = self.renumber_interface_PDB_file(chain_name, ofile)
            pair_of_files.append(new_ofile)
        return pair_of_files
    
    
    ## @}
    ## \name Basic Statistics
    ## @{

    ## Filter the shared residues at the interface:
    def filter_shared_interface(self):
        shared_interface_resids = {self.pair_of_chains[0]:[], self.pair_of_chains[1]:[]} # A dictionnary containing for each chain the old_index of the residues at the shared interface
        for new_resid in self.MISA.interface_pool.P.keys():
            if (new_resid in self.MISA.residue_mapping.new2old[self.pair_of_chains[0]].keys()) and (new_resid in self.MISA.residue_mapping.new2old[self.pair_of_chains[1]].keys()): # If the residue is part of both chain interfaces:
                shared_interface_resids[self.pair_of_chains[0]].append(self.MISA.residue_mapping.new2old[self.pair_of_chains[0]][new_resid])
                shared_interface_resids[self.pair_of_chains[1]].append(self.MISA.residue_mapping.new2old[self.pair_of_chains[1]][new_resid])
        return shared_interface_resids
    

    ## @}
    

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL:: Multiple_interface_string_alignment::Compute_interface_lRMSD,
##                            Compute the interface lRMSD for each pair of chain of a MISA.,
##                            Create an alignment matrix\, a distance matrix and the associated dendrogram showing the hierarchical clustering of the structure according to the lRMSD.
##                       }

#                            Input parameters:
#                              - len_ref (int) Number of residues implicated in the interface in the consensus sequence
#                              - rdir (str) Input directory, where to read the .pdb files
#                              - MISA (MISA) Contains all the chains corresponding to the same MISA_id (= from homologous chains)
#                              - prefix (str) : prefix to append to the output filenames
#                              - verbose (int) : verbosity parameter (between 0 and 3)
#                              - p (str) : occupancy-policy parameter
#                            Output (x3 in reality : one for each of the following mode in the computing of the lRMSD : C-alpha, backbone, all atoms)
#                              - Alignment_matrix : each case (i,j) corresponds to the number of commom particles between chain i and chain j
#                              - Distance_matrix : each case (i,j) correspond to the lRMSD between chain i and chain j
#                              - Dendrogram on the lRMSD, showing the hierarchical clustering between the structures


class Compute_interface_lRMSD:
    
    ## \name Constructions
    ## @{
    
    ## Initialization and creation of mandatory output repositories
    def __init__(self, rdir, rddir, rmdir, radir, MISA, prefix, verbose, p):
        self.MISA = MISA
        self.rdir, self.rddir, self.rmdir, self.radir = rdir, rddir, rmdir, radir
        self.prefix = prefix # Prefix for the output filenames
        self.verbose = verbose
        self.p = p # str between '1' and '5'
        # Create mandatory directories
        self.initialize_output_matrices()

    
    ## Initialize the distance matrices and the alignment matrices for the MISA
    def initialize_output_matrices(self):
        labels = self.MISA.header['name']
        self.distance_matrices  = {} # self.distance_matrices[grainmode] = np.array(N,N)
        self.alignment_matrices = {}
        for grainmode in [0,1,2]:
            self.distance_matrices[grainmode]  = np.zeros((len(labels), len(labels)))
            self.alignment_matrices[grainmode] = np.zeros((len(labels), len(labels)))


    ## @}
    ## \name Basic Statistics
    ## @{
    
    ## Compute lRMSD for a pair of files
    def run_for_files(self, pdbfile1, pdbfile2, grainmode):

        cmd = ["sbl-lrmsd-for-pdb-pair.exe", "-f", pdbfile1,"-f", pdbfile2 , "--grain-mode" , str(grainmode), "-p", "1"]
        cmd2 = "sbl-lrmsd-for-pdb-pair.exe -f %s -f %s --grain-mode %s -p %s" % (pdbfile1, pdbfile2, grainmode, self.p)
        try:
            assert shutil.which("sbl-lrmsd-for-pdb-pair.exe") != None
        except:
            print("sbl-lrmsd-for-pdb-pair.exe not in your PATH")
            sys.exit()
        if self.verbose in [1,3]:
            print(("Running %s" % cmd2))

        #p=Popen(cmd, stdout=PIPE, stdin=PIPE, stderr=PIPE)
        #result = p.stdout.read().decode('UTF-8')
        #print(result)

        try :
            result = subprocess.run(cmd, stdout=subprocess.PIPE).stdout.decode('utf-8')
            if self.verbose in [1, 3]:
                print(result)
            # result = re.sub("\n","__",result)

            # https://stackoverflow.com/questions/4703390/how-to-extract-a-floating-number-from-a-string
            # https://www.regular-expressions.info/refcapture.html

            # note that we are using non capturing groups (?: to define the hierarchy
            numeric_const_string = "(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+?)?"

            # first attempt: worked...but fooled when the output contained > 2 floating pointnumbers
            #rx = re.compile(numeric_const_string, re.VERBOSE)
            #tmp = rx.findall(result)

            # second attempt: build regex with explicit prefixes lRMSD: and #atoms:
            # note that the string uses two capturing groupes now
            re_str = "lRMSD:(%s)\s+\\#atoms:(%s)" % (numeric_const_string,"\d+")
            res_re = re.compile(re_str, re.VERBOSE)
            res_rem = res_re.search(result)
            if res_rem:
                tmp = res_rem.groups()
                if len(tmp) != 2:
                    sys.exit("Tuple of length 2 ie lRMSD and size expected")
                return list(tmp)
        except:
            pdb.set_trace()
            print("Could not infer lRMSD")
            #sys.exit("Could not infer lRMSD")


    ## Record the dendrogram figure associated to the hierarchical clustering of the lRMSD for each pair of files
    def plot_dendrogram(self, domain, matrix, labels, method='average'):
        # Drop the null values from the matrix
        for i in range(-1, -len(matrix)-1, -1):
            if np.sum(matrix[i]) <= 0: # <=> the domain was absent from chain labels[i]
                matrix = np.delete(matrix,i,1)
                matrix = np.delete(matrix,i,0)
                del labels[i]
        if self.verbose in [1, 3]:
            print('Constructing dendrogram')
        Plot_tools.plot_dendrogram(self, domain, matrix, labels, "%s/%s" %(self.rdir,self.rddir), self.verbose, method=method, xlabel='PDB structures', ylabel='lRMSB values')
    
    
    ## Construct the distance matrix For each pair of files and record the associated dendrogram 
    def compute_rmsd(self, pair_of_chains, pair_of_files, grainmode):
        
        try:
            lrmsd, alignment_size = self.run_for_files(pair_of_files[0], pair_of_files[1], grainmode)
        except:
            pdb.set_trace()
        i,j = self.MISA.header['name'].index(pair_of_chains[0]), self.MISA.header['name'].index(pair_of_chains[1])
        self.distance_matrices[grainmode][i][j], self.distance_matrices[grainmode][j][i]   = lrmsd, lrmsd
        self.alignment_matrices[grainmode][i][j], self.alignment_matrices[grainmode][j][i] = alignment_size, alignment_size
        if i== j:
            self.distance_matrices[i][i] = 0 # Sometimes, it's 10e-15, which is a problem for the dendrogram...


    ## Create the figures associated to the distance and alignment matrix
    def record_output_matrices(self):
        labels = self.MISA.header['name']
        for grainmode in [0, 1, 2]:
            title = "%s-%s_interface_with_grainmode_%s_with_%s_residues_ref" % (self.prefix, self.MISA.header['MISA_id'], str(grainmode), str(len(self.MISA.interface_pool.P.keys())))
            Plot_tools.record_matrix_as_heatmap(title, self.distance_matrices[grainmode], labels, "%s/%s" %(self.rdir,self.rmdir), self.verbose)
            Plot_tools.record_matrix_as_heatmap(title, self.alignment_matrices[grainmode], labels, "%s/%s" % (self.rdir,self.radir), self.verbose, fmt='g')
            self.plot_dendrogram(title, self.distance_matrices[grainmode], labels.copy(),method='average')
    ## @}

##################################################################################

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL:: Multiple_interface_string_alignment::Create_And_Compute_iRMSD,
##                            Main class to compute the iRMSD for one MISA.,
##                            Handle the call to the different sub classes.
##                       }


#                            Input parameters:
#                              - MISA (Multiple_interface_string_alignment.MISA_id_group_processor) Gathering of all the homologous chains, corresponding to one MISA_id
#                              - rdir (str) : directory where to create the new pdb files
#                              - prefix (str) : Prefix to append to the output filenames
#                              - verbose (int) : verbosity (int) between 0 and 3

class Create_And_Compute_iRMSD:
    ## \name Constructions
    ## @{
    
    ## Initialize the class
    def __init__(self, MISA, rdir, prefix, verbose, p):
        self.MISA    = MISA  # MISA_id_group_processor cf sbl-intervor...-comparator
        self.rdir    = rdir # output directory
        self.prefix  = prefix # Prefix for output filenames
        self.verbose = verbose # (int) between 0 and 3
        self.p       = p # (str) between '1' and '5'
        self.initialize_output_directories()

    
    ## Initialize the output directories
    def initialize_output_directories(self):
        self.rddir, self.rmdir, self.radir = "dendrograms", "matrices", "alignment_matrices"
        for to_create_dir in (self.rddir, self.rmdir, self.radir):
            if not os.path.exists("%s/%s" %(self.rdir, to_create_dir)):
                cmd = "mkdir %s/%s" % (self.rdir, to_create_dir)
                if self.verbose in [1,3]:
                    print(cmd)
                os.system(cmd)

    ## @}
    ## \name Internal Methods
    ## @{
    
    ## Compute the lRMSD for each pair of chain of the MISA
    def extract_interface_and_compute_lRMSD_all_pairs(self):
        rmsd_computer = Compute_interface_lRMSD(self.rdir, self.rddir, self.rmdir, self.radir, self.MISA, self.prefix, self.verbose, self.p)
        for pair_of_chains in itertools.combinations(self.MISA.header['name'] , 2):
            
            interface_extracter   = Extract_shared_PDB_interface(self.MISA, self.rdir, pair_of_chains, self.verbose)
            pair_of_files         = interface_extracter.create_pdb_files()
            for grainmode in [0,1,2]:
                rmsd_computer.compute_rmsd(pair_of_chains, pair_of_files, grainmode)
        rmsd_computer.record_output_matrices()


    ## Global run for the calculation of the iRMSD
    def run(self):
        if len(self.MISA.header['chain']) > 1: # More than 1 Chain_record_for_interface_string are necessary to compute a distance matrix
            self.extract_interface_and_compute_lRMSD_all_pairs()
            
        else:
            if self.verbose in [1,2,3]:
                print('No i-RMSD computed for %s, because more than 1 Chain_record_for_interface_string is necessary to compute a distance' % self.MISA.header['MISA_id']) 
    ## @}

#################################################################################
