#!/usr/bin/env python3
# -W ignore

import pdb as debug
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
from Bio import SeqIO
import pdb
import warnings

# import urllib
# url = "http://www.rcsb.org/pdb/download/downloadFile.do?fileFormat=pdb&compression=NO&structureId="

from Bio.PDB import PDBList
from Bio import PDB
from Bio.PDB import PDBIO
from Bio.PDB.PDBParser import PDBParser
import pdb as debuger

from SBL import SBL_PDB_toolbox
from SBL.SBL_PDB_toolbox  import SBL_PDB_toolbox

class Project:
    def __init__(self, options):
        self.options = options
        self.file_to_chains = dict()
        warnings.simplefilter("ignore")

    def download_pdb2(self, alist):
        for pdb_id in alist:
            pdb_id = re.sub(".pdb", "", pdb_id)
            print(pdb_id)
            downloader=PDBList()
            downloader.retrieve_pdb_file(pdb_id,file_format="pdb",pdir=self.options.odir)
            pdb_id = pdb_id.lower()
            fpath = "%s/%s.pdb" % (self.options.odir, pdb_id)
            cmd = "mv %s/pdb%s.ent %s" % (self.options.odir, pdb_id, fpath)
            os.system(cmd)

            if self.options.chains:
                list_of_chains = []
                SBL_PDB_toolbox.list_chains(fpath, list_of_chains)

    def run(self):
        # file contains the list to be donwloaded
        if self.options.fname != None and os.path.isfile(self.options.fname):
            pdb_ids = open(self.options.fname,"r").read().split()
            # list(set(list)) to remove duplicates
            print("Num files to be downloaded is ", len(list(set(pdb_ids))))
            self.download_pdb2(pdb_ids)
        else:
            self.download_pdb2(self.options.fnames)


#options
#i################################################################################
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="List of pdb_ids")
parser.add_argument("-F", "--fname", dest="fname", help="File listing the pdb ids to fetch")

parser.add_argument("-d", "--odir", dest="odir", default=".", help="Output directory")
parser.add_argument("-c", "--list-chains", action="store_true", dest="chains", default=False, help="List chains in each file")

options = parser.parse_args()
proj   = Project(options)
proj.run()
