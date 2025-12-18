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
from glob import glob
from pathlib import Path

from SBL import SBL_PDB_toolbox
from SBL.SBL_PDB_toolbox  import SBL_PDB_toolbox

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)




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
            downloader.retrieve_pdb_file(pdb_id,file_format=self.options.format,pdir=self.options.odir)
            pdb_id = pdb_id.lower()
            fpath = "%s/%s.pdb" % (self.options.odir, pdb_id)

            if self.options.format == 'pdb':
                cmd = "mv %s/pdb%s.ent %s" % (self.options.odir, pdb_id, fpath)
                os.system(cmd)
            #print("Executing ", cmd)

            if self.options.chains:
                list_of_chains = []
                SBL_PDB_toolbox.list_chains(fpath, list_of_chains)

    def download_AF_files(self):
            directory = getenv_or_die("AFDB")
            for p in self.options.afnames:
                pattern = f"*{p}*.pdb"
                print(directory, pattern)
                #files = glob(f"{directory}/{pattern}")
                files = list(Path(directory).rglob(pattern))
                for found in files:
                    os.system( f"cp {found} ." )
                print(files)

    def run(self):
        assert(self.options.format == 'pdb' or self.options.format == 'mmCif')

        # file contains the list to be donwloaded
        if self.options.fname != None and os.path.isfile(self.options.fname):
            pdb_ids = open(self.options.fname,"r").read().split()
            # list(set(list)) to remove duplicates
            print("Num files to be downloaded is ", len(list(set(pdb_ids))))
            self.download_pdb2(pdb_ids)
        elif self.options.fnames is not None:
            self.download_pdb2(self.options.fnames)

        elif self.options.afnames is not None:
            self.download_AF_files()
        else:
            print("Specify the file/list of files to fetch")

#options
#i################################################################################
#parser = argparse.ArgumentParser(description='My parser')
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)


parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="List of pdb_ids")
parser.add_argument("--afnames", nargs='+', dest="afnames", help="List of AlphaFold pdb_ids. NB: requires ENV{AFDB} to point to the AlphaFold database.")

parser.add_argument("-F", "--fname", dest="fname", help="File listing the files/models ids to fetch")

parser.add_argument("--format", dest="format", default="pdb", help="Format: pdb (default) of mmCif")

parser.add_argument("-d", "--odir", dest="odir", default=".", help="Output directory")
parser.add_argument("-c", "--chains", action="store_true", dest="chains", default=False, help="List chains in each file")

parser.add_argument("-v", action="store_true", dest="verbose", default=False, help="Verbose")

options = parser.parse_args()
proj   = Project(options)
proj.run()
