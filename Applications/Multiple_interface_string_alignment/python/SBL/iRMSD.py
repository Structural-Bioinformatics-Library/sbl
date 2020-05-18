#!/usr/bin/python3

import re
import sys
import pdb
import argparse as ap
import os
import itertools
import math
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
# inspired from https://biopython.org/DIST/docs/api/Bio.PDB.Dice-pysrc.html#ChainSelector
# To filter the atoms from the new .pdb file
class ResSelector:
    """
    Allow to select only the wanted residues from the wanted chains
    xfc comment on args of __init__
    Input:
    Output:
    """

    def __init__(self, MISA_chain_id, res_ids_interface):
        self.MISA_chain_id = MISA_chain_id # 'A'
        self.res_ids_interface = res_ids_interface # [417, 455, ... ]

    def accept_model(self, model):
        """No constraint on the model"""
        return 1

    def accept_chain(self, chain):
        """Verify if chain match one of the chain identifiers."""
        if chain.get_id() == self.MISA_chain_id:
            return 1
        else:
            return 0

    def accept_residue(self, residue):
        """Verify if a residue sequence is in the interface"""
        hetatm_flag, resseq, icode = residue.get_id()
        if resseq in self.res_ids_interface:
            return 1
        else:
            return 0

    def accept_atom(self, atom):
        """ No constraint on the atoms"""
        return 1
###################################$$$$$$$$$$$$$$$$$$$$$$$$$$$$$####
class Tools:
    """
    # xfc rename as Plot_tools
    Input:
    Output:
    """

    def __init__(self):
        return

    # "Default" method to plot a dendrogram from a distance matrix
    @staticmethod
    def plot_dendrogram(self, title, full_matrix, labels, odir, method='average', xlabel='x', ylabel='y'):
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


    # Default method to plot a distance matrix
    @staticmethod
    def record_distance_matrix(title, full_matrix, labels, odir, fmt='.2f'):
        title = title.split(" ")[0]
        plt.figure(figsize = (len(full_matrix),math.ceil(len(full_matrix)/4)))
        plt.title(title)
        sn.heatmap(full_matrix, xticklabels=labels, yticklabels=labels, annot=True, fmt=fmt, linewidths=.5)
        filename_pdf = '%s/%s.pdf' % (odir, title)
        plt.savefig(filename_pdf, bbox_inches='tight')
        plt.close()

    # Return the pdb id from the path of a pdb_file
    # 'toto/tata/6vsb.pdb' -> '6vsb'
    @staticmethod
    def path2id(filename):
        return filename.split("/")[-1].split('.')[0]

####################################################################
#xfc Extract_PDB_interface
"""
Creates a new PDB file containing the interface atoms extracted/found in a Chain_record_for_interface_string (see Multiple_interface_string_alignment.py)
xfc rename as  Extract_PDB_interface
"""
class extract_PDB_interface:
    def __init__(self, mcgp, rdir):
        self.all_records = mcgp.all_records
        self.res_ids_interface, self.sequence = list(mcgp.dic_consensus.keys()), list(mcgp.dic_consensus.values())
        self.rdir = rdir
        self.rfdir = "%s/pdb-files" % rdir
        for dirs in [self.rdir, self.rfdir]:
            if not os.path.exists(dirs): os.system("mkdir %s" % dirs)


        self.p = PDBParser(PERMISSIVE=1,QUIET=True)

# xfc: remove _rbd_
    def only_rbd_interface(self, record, wfile):
        parser = PDBParser()
        structure = parser.get_structure('struct', record.pdbfile )
        sel = ResSelector(record.chain, self.res_ids_interface)
        io = PDBIO()
        io.set_structure(structure)
        print('rdir', self.rdir)
        ofile = "%s/%s-%s.pdb" % (self.rfdir, record.chain, record.pdbid)
        io.save(ofile, sel)
        wfile.write("%s/%s-%s.pdb\n" % (self.rfdir, record.chain, record.pdbid))


    def create_pdb_files(self):
        with open("%s/files.txt" % self.rfdir, 'w') as wfile:
            for record in self.all_records:
                self.only_rbd_interface(record, wfile)
        return

"""
Given a list of  Chain_record_for_interface_string, computes the interface lRMSD for each pair.
# xfc rename Compute_RMSD_Interface as Compute_interface_lRMSD_for_pairs
"""
class Compute_RMSD_Interface:
    def __init__(self, len_ref, rdir, all_records, prefix):

        self.rdir = rdir
        self.prefix = prefix # Prefix for the output filenames

        # Create mandatory directories
        self.rddir, self.rmdir, self.radir = "dendrograms", "matrices", "alignment_matrices"
        for to_create_dir in (self.rddir, self.rmdir, self.radir):
            if not os.path.exists(to_create_dir):
                cmd = "mkdir %s/%s" % (self.rdir, to_create_dir)
                os.system(cmd)

        self.get_files() # One file per chain : ['./pdb-files/A-6vsb.pdb', ... ]
        self.len_ref = len_ref
        self.dic_state = {"%s-%s" %(record.chain, record.pdbid):record.tag for record in all_records}
        self.MISA_chain_id = all_records[0].MISA_chain_id # A1 for example
        self.pairwise_results = []


    def get_files(self):
        files = []
        with open('%s/pdb-files/files.txt' % self.rdir, 'r') as file:
            files = [line.split('\n')[0] for line in file.readlines()]
        self.files = files


    def run_for_files(self, pdbfile1, pdbfile2, grainmode):

        cmd = ["sbl-lrmsd-for-pdb-pair.exe", "-f", pdbfile1,"-f", pdbfile2 , "--grain-mode" , str(grainmode), "-p", "1"]
        cmd2 = "sbl-lrmsd-for-pdb-pair.exe -f %s -f %s --grain-mode %s -p 1" % (pdbfile1, pdbfile2, grainmode)
        print(("Running %s" % cmd2))

        #p=Popen(cmd, stdout=PIPE, stdin=PIPE, stderr=PIPE)
        #result = p.stdout.read().decode('UTF-8')
        #print(result)


        result = subprocess.run(cmd, stdout=subprocess.PIPE).stdout.decode('utf-8')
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
        else:
            sys.exit("Could not infer lRMSD")



    def plot_dendrogram(self, domain, matrix, labels, method='average'):
        # Drop the null values from the matrix
        for i in range(-1, -len(matrix)-1, -1):
            if np.sum(matrix[i]) <= 0: # <=> the domain was absent from chain labels[i]
                matrix = np.delete(matrix,i,1)
                matrix = np.delete(matrix,i,0)
                del labels[i]
        Tools.plot_dendrogram(self, domain, matrix, labels, "%s/%s" %(self.rdir,self.rddir), method=method, xlabel='PDB structures', ylabel='lRMSB values')

    def compute_rmsd(self):
        labels = ["%s-%s" %(self.dic_state[Tools.path2id(file)],Tools.path2id(file)) for file in self.files]
        for grainmode in [0,1,2]:
            print('grain mode', grainmode)
            distance_matrix = np.zeros((len(labels), len(labels)))
            alignment_matrix = np.zeros((len(labels), len(labels)))
            for file_1 in self.files:
                for file_2 in self.files:
                    lrmsd, alignment_size = self.run_for_files(file_1, file_2, grainmode)
                    i,j = self.files.index(file_1), self.files.index(file_2)
                    distance_matrix[i][j], distance_matrix[j][i] = lrmsd, lrmsd
                    alignment_matrix[i][j], alignment_matrix[j][i] = alignment_size, alignment_size
                    if i== j:
                        distance_matrix[i][i] = 0 # Sometimes, it's 10e-15, which is a problem for the dendrogram...

            title = "%s-%s_interface_with_grainmode_%s_with_%s_residues_ref" % (self.prefix, self.MISA_chain_id, str(grainmode), str(self.len_ref))
            Tools.record_distance_matrix(title, distance_matrix, labels, "%s/%s" %(self.rdir,self.rmdir))
            Tools.record_distance_matrix(title, alignment_matrix, labels, "%s/%s" % (self.rdir,self.radir), fmt='g')
            self.plot_dendrogram(title, distance_matrix, labels.copy(),method='average')


##################################################################################
class Create_And_Compute_iRMSD:
    def __init__(self,mcgp,rdir, prefix):
        self.mcgp  = mcgp  # Group Chain Id cf sbl-intervor...-comparator
        self.rdir = rdir # output directory
        self.prefix = prefix # Prefix for output filenames

    def run(self):
        if len(self.mcgp.all_records) > 1: # More than 1 Chain_record_for_interface_string are necessary to compute a distance matrix
            interface_extracter = extract_PDB_interface(self.mcgp, self.rdir)
            interface_extracter.create_pdb_files()
            len_interface = len(self.mcgp.dic_consensus.keys())
            rmsd_computer = Compute_RMSD_Interface(len_interface, self.rdir, self.mcgp.all_records, self.prefix)
            rmsd_computer.compute_rmsd()

#################################################################################
