#! /usr/bin/python

import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import random

#import numpy
from Bio import PDB
from Bio.PDB import PDBIO
from Bio.PDB.PDBParser import PDBParser

import numpy as np

# Project
#i################################################################################
def change_coords_dist(xyz, d):
    print(xyz)
    for i in range(0,3):
        xyz[i] = xyz[i] + random.uniform(0, d)
    #print xyz
    return xyz


def sample_spherical(npoints=1, ndim=3):
    vec = np.random.randn(ndim, npoints)
    vec /= np.linalg.norm(vec, axis=0)
    return vec

def change_coords_sphere(xyz, d):
    npoints=1; ndim =3;
    rd = sample_spherical(npoints, ndim)
    #print xyz
    for i in range(0,3):
        xyz[i] = xyz[i] + d*rd[i][0]
    #print xyz
    #sys.exit()



class Project:
    def __init__(self, options):
        self.options = options

# chains: C (state A), B (state E)
# subdomains:
# PC1 aa: 573-668
# PC2 aa: 680-717 816-859

    def run(self):
        # https://github.com/biopython/biopython/tree/master/Bio/PDB
        p=PDBParser()
        structure=p.get_structure('my-name', self.options.ifname)

        for model in structure:
            for chain in model:
                num_res = 0
                print("Parsing ", chain.__repr__())

                for residue in chain:
                    num_res += 1
                    for atom in residue:
                        xyz = atom.get_coord()
                        # xyzp = change_coords_dist(xyz, float(self.options.dist))
                        xyzp = change_coords_sphere(xyz, float(self.options.dist))
                        #atom.set_coord(xyzp)
                print(num_res)

        if False:
            ofname = self.options.ifname
            ofname = re.sub(".pdb", "-new.pdb", ofname)
            pdb_io = PDB.PDBIO()
            pdb_io.set_structure(structure)
            pdb_io.save(ofname)


##================================================================================
#options


parser = OptionParser()
# fetch one file
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Fetch one pdb file")
parser.add_option("-C", "--chain", dest="chain", metavar="FILE", help="Chain")
parser.add_option("-d", "--dist", dest="dist", default=0.1, metavar="FILE", help="Distance delta")



(options, args) = parser.parse_args()

proj = Project(options)

proj.run()
