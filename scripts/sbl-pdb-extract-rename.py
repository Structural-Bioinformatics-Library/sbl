#! /usr/bin/python

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

#import numpy
import Bio
from Bio import PDB
from Bio.PDB import PDBIO
from Bio.PDB.PDBParser import PDBParser

## AA selector based upon resid and/or chain id
## Information used is the full_id of the residue, returned by Bio.PDB. exple:
#('monomer', 0, 'C', (' ', 1, ' '))
# aa can be filtered using the chain id or the resid/insertion code
#
# For the creation from file, fancy regex are used
#https://stackoverflow.com/questions/16321007/python-regular-expression-regex-match-comma-separated-number-why-does-this-n
# https://docs.python.org/2/howto/regex.html : key is non capturing group, see (?:
#i################################################################################
class AA_selector:
    def __init__(self):
        self.indices = []
        self.ranges = []
        self.chains = []

    def add_list_indices(self, list_indices):
        self.indices = list_indices
    def add_list_ranges(self, list_ranges):
        self.ranges = list_ranges
    def add_list_chains(self, list_chains):
         self.chains = list_chains

    # collects list of indices and ranges from PDB txt file
    #residues: 12 14 25-36 50 70-100
    #residues: 4 6  8
    #todo: add line to specify chains that is chains: AE
    def set_from_file(self, ifname):
        lines = open(ifname).readlines()
        for line in lines:
            print line
            #rem = re.findall(one, line)
            rem = re.findall( r"\d+(?:-\d+)?", line)
            for m in rem:
                aux = re.split("-", m)
                if len(aux)==2:
                    a = int(aux[0]); b = int(aux[1])
                    self.ranges.append( (min(a,b), max(a,b)) )
                elif len(aux)==1:
                    self.indices.append(int(aux[0]))
                else:
                    sys.exit("Num of intes should be one or two")
        print "Indices:",self.indices
        print "Ranges:",self.ranges

    ## full_id looks like
    #('monomer', 0, 'C', (' ', 1, ' '))
    def filter_aa(self, full_id):
        resid = int(full_id[3][1])
        chainid = full_id[2]

        # filter using resid
        #pdb.set_trace()
        keep_index = True
        if len(self.indices)>0:
            keep_index = False
            for i in self.indices:
                if resid == i:
                    keep_index = True

        keep_range = True
        if len(self.ranges)>0:
            keep_range = False
            for r in self.ranges:
                if resid >= r[0] and resid <= r[1]:
                    keep_range = True


        keep_chain = True
        if len(self.chains)>0: keep_chain = (chainid in  self.chains)
        #pdb.set_trace()

        return keep_index and keep_range and keep_chain


# We first define selectors to isolate the 3 parts of the protein: PC1, PC2, the rest
# Uses 2 selectors to define 2 regions of interest in a protein
# Renames the chain ids for these 2 regions; dumps a new PDB
# NB: requires editing the Bio.PDB data structure to detach the 2 regions of interest
# http://lists.open-bio.org/pipermail/biopython/2009-July/011571.html
#i################################################################################
Select = Bio.PDB.Select

# Filter residue using resid and/or chainid
class SelectPC(Select):
    def __init__(self):
        self.sel = AA_selector()

    def add_list_ranges(self, list_of_ranges):
        self.sel.add_list_ranges( list_of_ranges )

    def add_list_chains(self, list_chains):
        self.self.add_list_chains(list_chains)

    def accept_residue(self, residue):
        return self.sel.filter_aa( residue.get_full_id() )


# Filter residue using the complement of a resid spec
class SelectPC_complement(Select):
    def __init__(self):
        self.sel = AA_selector()

    def add_list_ranges(self, list_of_ranges):
        self.sel.add_list_ranges( list_of_ranges )

    def accept_residue(self, residue):
        return not self.sel.filter_aa( residue.get_full_id() )

# Main class. Use use BiopythonPDB to extract the partners  (PC1 and PC2) and
# the rest of the molecule, and re-insert PC1 and PC2 into the rest, with different chain names
# Use as follows: pdb-select-biopython.py -f 2dr6-chainC-stateA.pdb
#
# Note that the selection mechanism uses Select filter from Biopython
#i################################################################################

## ~/dulfer-fcazals> sbl-pdb-extract-rename.py -f 2dr6-chainC-stateA.pdb
class Project:
    def __init__(self, options):
        self.options = options

# chains: C (state A), B (state E)
# subdomains:
# PC1 aa: 573-668
# PC2 aa: 680-717 816-859

    def run(self):
        p=PDBParser()
        structure=p.get_structure('monomer', self.options.ifname)
        io=PDBIO()
        io.set_structure(structure)


        # select the 3 regions
        sel1 = SelectPC();
        sel1.add_list_ranges( [ (573, 668)] )
        io.save('PC1.pdb', sel1)

        sel2 = SelectPC();
        sel2.add_list_ranges( [(680, 717), (816,859)] )
        io.save('PC2.pdb', sel2)

        sel_rest = SelectPC_complement();
        sel_rest.add_list_ranges( [(573, 668), (680, 717), (816,859)] )
        io.save('rest.pdb', sel_rest)

         # # manipulation of chains
         # https://stackoverflow.com/questions/29071819/how-the-multiple-pdbs-can-be-written-in-single-pdb-file-using-biopython-librarie

         # partner 1: PC1 and its chains (one here)
        structure_one=p.get_structure('PC1', 'PC1.pdb')
        io_one=PDBIO()
        io_one.set_structure(structure_one)
        chains_one = list(structure_one.get_chains())

        # partner 2: PC2 and its chains (one here)
        structure_two=p.get_structure('PC2', 'PC2.pdb')
        io_two=PDBIO()
        io_two.set_structure(structure_two)
        chains_two = list(structure_two.get_chains())

        # main struct: monomor minus PC1 and PC2 and its chains (one here)
        structure_rest=p.get_structure('rest', 'rest.pdb')
        io_rest=PDBIO()
        io_rest.set_structure(structure_rest)
        chains_rest = list(structure_rest.get_chains())

        # renaming and manipulation of chains
        chains_one[0].id = 'Y'         # rename chain as Y
        chains_one[0].detach_parent()  # Detach this chain from structure_one

        chains_two[0].id = 'Z'         # rename chain as Z
        chains_two[0].detach_parent()  # Detach this chain from structure_one

        structure_rest[0].add(chains_one[0])          # Add it onto structure1
        structure_rest[0].add(chains_two[0])          # Add it onto structure1

        # save structure
        ofname = self.options.ifname
        ofname = re.sub(".pdb", "", ofname)
        ofname = "%s--PC1asChainY--PC2asChainZ.pdb" % ofname

        pdb_io = PDB.PDBIO()
        pdb_io.set_structure(structure_rest[0])
        pdb_io.save(ofname)


##================================================================================
#options


parser = OptionParser()
# fetch one file
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Fetch one pdb file")


(options, args) = parser.parse_args()
proj = Project(options)
proj.run()
