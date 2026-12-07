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

from SBL.SBL_PDB_toolbox import *
#from SBL.SBL_PDB_toolbox  import SBL_PDB_toolbox

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


## Main class
#i################################################################################
class Project:
    def __init__(self, options):
        self.options = options
        self.file_to_chains = dict()
        warnings.simplefilter("ignore")

    # list of pdbis, and list of list of chains
    def download_pdb2(self, pdbids, chains_per_pdbid):
        for i in range(0,len(pdbids)):
            pdbid = pdbids[i]
            pdbid = re.sub(".pdb", "", pdbid)
            print(f"Processing {pdbid} for chains {chains_per_pdbid}")

            # print(pdbid)
            downloader=PDBList()
            downloader.retrieve_pdb_file(pdbid,file_format=self.options.format,pdir=self.options.odir)
            pdbid = pdbid.lower()
            fpath = "%s/%s.pdb" % (self.options.odir, pdbid)

            if self.options.format == 'pdb':
                cmd = "mv %s/pdb%s.ent %s" % (self.options.odir, pdbid, fpath)
                os.system(cmd)
            #print("Executing ", cmd)

            if len(pdbids)==len(chains_per_pdbid):
                chains = chains_per_pdbid[i]
                SBL_PDB_toolbox.list_chains(fpath, chains, None, self.options.min_resolution)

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

        # -F: file contains the list to be donwloaded
        if self.options.Fname != None and os.path.isfile(self.options.Fname):
            pdb_ids = open(self.options.Fname,"r").read().split()
            print("Num files to be downloaded is ", len(list(set(pdb_ids))))

            if self.options.chains == ["*"]:
                chains_per_pdbid = len(pdb_ids) * ["*"]
            else:
                chains_per_pdbid = [] # we impose : no chain parsing
            self.download_pdb2(pdb_ids, chains_per_pdbid)

        # -G: file contains the list of files + chains to be inspected
        elif self.options.Fname_with_chains != None and os.path.isfile(self.options.Fname_with_chains):
            lines = open(self.options.Fname_with_chains,"r").readlines()
            pairs_pdbfpath_chains = []
            for l in lines:
                l = l.strip()
                if not l:
                    continue

                pdbid_chains = parse_pdb_chains_in_line(l)
                pairs_pdbfpath_chains.append( pdbid_chains )

            pdbids =            [p[0] for p in pairs_pdbfpath_chains]
            chains_per_pdbid =  [p[1] for p in pairs_pdbfpath_chains]
            print("Num files to be downloaded is ", len(list(set(pdbids))))
            self.download_pdb2(pdbids, chains_per_pdbid)

        # 1 or several files specified
        elif self.options.fnames is not None:
            chains_per_pdbid = []

            # one file with chains specified
            if len(self.options.fnames)==1 and len(self.options.chains)>0:
                chains_per_pdbid = [self.options.chains]
            self.download_pdb2(self.options.fnames, chains_per_pdbid)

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

parser.add_argument("-F", "--fname", dest="Fname", help="File listing the files/models ids to fetch")
parser.add_argument("-G", "--gname", dest="Fname_with_chains", help="File listing the files/models ids to fetch: one per line plus : plus list of chains")


parser.add_argument("--format", dest="format", default="pdb", help="Format: pdb (default) of mmCif")
parser.add_argument("-d", "--odir", dest="odir", default=".", help="Output directory")

#parser.add_argument("-c", "--chains", dest="chains", default=['*'], help="List chains in each file")
parser.add_argument("-c", "--chains", nargs="*", default=None, dest="chains", help="List chains in each file (default: [], if flag only: ['*'])")

parser.add_argument("-r", "--res", dest="min_resolution", type=float, default=None, help="Minimum resolution")

parser.add_argument("-v", action="store_true", dest="verbose", default=False, help="Verbose")

options = parser.parse_args()
args = parser.parse_args()

if options.chains is None:
    # -c not specified
    options.chains = []
elif not options.chains:
    # -c specified with no values
    options.chains = ["*"]

proj   = Project(options)
proj.run()
