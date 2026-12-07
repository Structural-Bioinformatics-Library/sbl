#!/usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess
import random
import numpy as np
import warnings
from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools
from Bio.PDB import Select
from Bio import PDB

from SBL.SBL_PDB_toolbox import *
from SBL_PDB_toolbox  import SBL_PDB_toolbox


class Chain_selector(Select):
    def __init__(self, chain_id):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.get_id() == self.chain_id

def chains_in_structure(structure):
    chain_ids = set()
    for model in structure:
        for chain in model:
            chain_ids.add(chain.get_id())
    return chain_ids






class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.options = options
        self.file_to_chains = dict()

    def run(self):
        # applies to any cif file
        SBL_PDB_toolbox_base.auth_chains = self.options.auth_chains
        pairs_pdbfpath_chains = [] # a list of pairs (pdb_filepath, chainid)

        # file listing the pdb files and the chains
        if self.options.fname:
            #lines = open(self.options.fname,"r").read().split()
            #before = [re.split(":", x) for x in lines]

            lines = open(self.options.fname,"r").readlines()
            pairs_pdbfpath_chains = []
            for l in lines:
                l = l.strip()
                pdbid_chains = parse_pdb_chains_in_line(l)
                pairs_pdbfpath_chains.append( pdbid_chains )
            #sys.exit(pairs_pdbfpath_chains)

            if self.options.to_lower:
                pairs_pdbfpath_chains = [ [aux[0].lower(), aux[1]] for aux in pairs_pdbfpath_chains]

        # list of pdb files
        elif self.options.fnames:
            for i in range(0, len(self.options.fnames)):
                if len(self.options.fnames) == len(self.options.chains):
                    pairs_pdbfpath_chains.append( (self.options.fnames[i], self.options.chains[i]) )
                else:
                    # empty list: no chain spec => parse all chains
                    pairs_pdbfpath_chains.append( (self.options.fnames[i], []) )


        elif self.options.idir:
            cmd = "ls %s/*.pdb" % self.options.idir
            lines = os.popen(cmd).readlines()
            pairs_pdbfpath_chains = [(l.rstrip(), []) for l in lines]
            pdbs = [l.rstrip() for l in lines]

        ## ACTIONS
        # batch of files
        if "convert" in self.options.actions:
            for (fpath,c) in pairs_pdbfpath_chains:
                ofpath = re.sub(r"\.cif", r".pdb", fpath)

                #parser = MMCIFParser(auth_chains=self.options.auth_chains)
                #structure = parser.get_structure('structure_id', f)
                structure = SBL_PDB_toolbox_base.get_structure(f)

                io = PDBIO()
                io.set_structure(structure)
                io.save(ofpath)
                print("Saved ",ofpath)

                io = PDBIO()
                io.set_structure(structure)
                io.save("chain_A.pdb", Chain_selector("A"))

        # split a cif file into pdb files
        elif "split" in self.options.actions:
            for (fpath,c) in pairs_pdbfpath_chains:
                ofpath_prefix = re.sub(r"\.cif", "", fpath)

                #parser = MMCIFParser(auth_chains=self.options.auth_chains)
                #structure = parser.get_structure('structure_id', fpath)
                structure = SBL_PDB_toolbox_base.get_structure(fpath)

                chains = chains_in_structure(structure)
                for c in chains:
                    io = PDBIO()
                    io.set_structure(structure)

                    ofpath = ofpath_prefix + f"-{c}.pdb"
                    print(f"dumping {ofpath}")
                    io.save(ofpath, Chain_selector(c))

        # a few files: just provide info of the chains specified, or all chains
        else:
            for i in range(0, len(pairs_pdbfpath_chains)):
                pdbid,chains = pairs_pdbfpath_chains[i]
                for a in self.options.actions:
                    if a == 'c':
                        arange = None
                        if self.options.arange is not None:
                            arange = range(int(self.options.arange[0]), int(self.options.arange[1]))
                        SBL_PDB_toolbox.list_chains(pdbid, chains, arange, self.options.min_resolution)
                    elif a == 'clashes':
                        SBL_PDB_toolbox.steric_clashes(pdbid, chains)
                    elif a == 'h':
                        SBL_PDB_toolbox.list_helices(pdbid) # pdb only




##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-d", "--idir", default=None, dest="idir", help="input directory with input pdb/mmcif files")

parser.add_argument("-f", "--fnames", nargs='*', default=[], dest="fnames", help="PDB filenames; options --chains must be used")

parser.add_argument("-c", "--chains", nargs='*', dest="chains", default=[], help="Chains selector")
parser.add_argument("--auth-chains",  action=argparse.BooleanOptionalAction, dest="auth_chains",  default=True,  help="Use author chain IDs; use --no-auth-chains for False")

parser.add_argument("--range", nargs=2, dest="arange", help="For each chain: python range of resids to display")
parser.add_argument("-r", "--res", dest="min_resolution", type=float, default=None, help="Minimum resolution")

parser.add_argument("-F", "--fname", dest="fname", help="File listing the pdbid:chainid to be processed")
parser.add_argument('-l', action="store_true", dest="to_lower", default=False, help="Convert filenames to lowercase")



parser.add_argument("-a, --action", dest="actions", nargs='+', default=['c'], help="Actions: c:chains h:helices af:alphafold convert:cif-to-pdb clashes:clashes split:split-by-chain-cif-into-pdb")

options = parser.parse_args()
proj   = Project(options)
proj.run()
