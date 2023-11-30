#!/usr/bin/python -W ignore

"""
This simple script can be used to download
pdb files directly from internet
usage: python getpdb.py <pdbids>
example: python getpdb.py 3ZBQ 4HXP 4HXM 4B8F
"""

import pdb as debug
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
from Bio import SeqIO

import urllib
url = "http://www.rcsb.org/pdb/download/downloadFile.do?fileFormat=pdb&compression=NO&structureId="

from Bio.PDB import PDBList
from Bio import PDB
from Bio.PDB import PDBIO
from Bio.PDB.PDBParser import PDBParser
import pdb as debuger

from SBL import SBL_PDB_toolbox
from  SBL_PDB_toolbox  import SBL_PDB_toolbox

# Project
#i################################################################################

# Initial downloader ... pbs in python3
# https://stackoverflow.com/questions/37335759/using-python-to-download-specific-pdb-files-from-protein-data-bank
def download_pdb(pdbcode, datadir, downloadurl="https://files.rcsb.org/download/"):
    """
    Downloads a PDB file from the Internet and saves it in a data directory.
    :param pdbcode: The standard PDB ID e.g. '3ICB' or '3icb'
    :param datadir: The directory where the downloaded file will be saved
    :param downloadurl: The base PDB download URL, cf.
        `https://www.rcsb.org/pages/download/http#structures` for details
    :return: the full path to the downloaded PDB file or None if something went wrong
    """
    pdbfn = pdbcode + ".pdb"
    url = downloadurl + pdbfn
    outfnm = os.path.join(datadir, pdbfn)
    try:
        urllib.request.urlretrieve(url, outfnm)
        return outfnm
    except Exception as err:
        print(str(err), file=sys.stderr)
        return None



# Tuned version, for the Bioinformatics paper by Deane et al
# The text file collates chainid+num conformations per chain to each pdbid, eg:
# See material/deane-bioinformatics-2017/deane-loops-high-variation.txt
def download_deane(pdb_ids, odir):
    for tmp in pdb_ids:
        pdb_id = tmp[0:4]; pdb_id = pdb_id.lower()
        chain = tmp[4]; chain = chain.upper()
        print(pdb_id)
        downloader=PDBList()
        downloader.retrieve_pdb_file(pdb_id,file_format="pdb",pdir=odir)
        cmd = "mv %s/pdb%s.ent %s/%s-%s.pdb" % (odir,pdb_id, odir, pdb_id,chain)
        os.system(cmd)

class Project:
    def __init__(self, options):
        self.options = options
        # print(self.options)
        self.pdb_ids_list = []
        self.file_to_chains = dict()

    # Provided by Timothee
    def download_pdb2(self, odir):
        for pdb_id in self.pdb_ids_list:
            print(pdb_id)
            downloader=PDBList()
            downloader.retrieve_pdb_file(pdb_id,file_format="pdb",pdir=odir)
            pdb_id = pdb_id.lower()
            opath = "%s/%s.pdb" % (odir, pdb_id)
            cmd = "mv %s/pdb%s.ent %s/%s.pdb" % (odir,pdb_id, odir, pdb_id)
            os.system(cmd)

            if self.options.chains:
                SBL_PDB_toolbox.list_chains(f)

    def run(self):
        # single file passed: if it exists, we assume it contains the list of ids to download
        # file contains the list to be donwloaded
        if len(self.options.fnames)==1 and os.path.isfile(self.options.fnames[0]):
            self.pdb_ids_list = open(self.options.fnames[0],"r").read().split()
            print(self.pdb_ids_list)
            self.download_pdb2(self.options.odir)
        else:
            self.pdb_ids_list = self.options.fnames
            self.download_pdb2(self.options.odir)

        if self.options.chains:
            print("\nTuple for each chain: (model index, chain id, num aa in sequence, num aa present in PDB,  resid_min, resid_max, resid_max-resid_min+1)")
            for pdb in self.file_to_chains.keys():
                print(pdb, self.file_to_chains[pdb])

#options
#i################################################################################
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="fname")
parser.add_argument("-d", "--odir", dest="odir", default=".", help="Output directory")
parser.add_argument("-c", "--list-chains", action="store_true", dest="chains", default=False, help="List chains in each file")

options = parser.parse_args()
proj   = Project(options)
proj.run()
