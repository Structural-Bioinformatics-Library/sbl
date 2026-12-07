import os
import pdb
import sys
import glob

from multiprocess import Pool
import multiprocessing
import matplotlib.pyplot as plt
import itertools

import statistics
import numpy as np

from Bio import SearchIO
from Bio.PDB.PDBParser import PDBParser
from Bio import PDB
from Bio.PDB import PDBIO
from Bio import SeqIO
from Bio.PDB.Polypeptide import PPBuilder
# from Bio.PDB.Polypeptide import three_to_one
from Bio.SeqUtils import seq1

from SBL.SBL_pytools import *
from SBL.SBL_PDB_toolbox import *



# AF analysis tools
#i################################################################################
class AF_toolbox:
    @staticmethod
    def prepare_directory(dpath):
        dname_base = os.path.split(dpath)[0]
        dname = os.path.split(dpath)[1]
        gzs = glob.glob(os.path.join(dpath, "*.pdb"))
        if len(gzs) == 0:
            tarf = SBL_pytools.find_file_in_output_directory("tar", dpath)
            os.chdir(dpath)
            cmd = "tar xf %s --overwrite"  % os.path.split(tarf)[1]
            print(cmd)
            os.system(cmd); print("done")
        else:
            print("PDB files found")

        gzs = glob.glob(os.path.join(dpath, "*.pdb.gz"))
        if len(gzs)>0:
            # cmd = "gunzip -f *pdb*gz" # pb if too many files
            cmd = r"find . -name \"*.pdb.gz\" -exec gunzip {} \;"
            print(cmd);
            os.system(cmd); print("done")
        else:
            print("No gz file found")

    @staticmethod
    def AF_PDB_loader_pLDDT_coords(pdb_fpath, dump=True):
        model = AF_toolbox.AF_PDB_loader(pdb_fpath, dump=True)
        resids = []
        arrays = []
        Ca_index = 0
        pLDDT_pairs = []
        seq_list = []
        for chain in model:
            for res in chain:
                if PDB.is_aa(res):
                    # ('my-name.pdb', 0, 'A', (' ', 2, ' ')) pdb/model/chain/residue
                    fid = res.get_full_id()
                    rid = fid[3][1] # resid
                    ic = fid[3][2]  # insertion code
                    resids.append(rid)

                    #one_letter = three_to_one(res.get_resname(), custom_map={"MSE": "M"})
                    seq_list.append(seq1(res.get_resname()))

                # NB: atom.coord: flat np array with x,y,z
                for atom in res:
                    if atom.name == "CA":
                        arrays.append(atom.coord)
                        pLDDT_pairs.append( (Ca_index, atom.bfactor) )
                        Ca_index += 1

        if not resids:
            return (False, False)

        (stretches, gaps) = get_stretches_and_gaps_sizes(resids)
        #assert(len(gaps)==0)
        #print(len(pLDDT_pairs),  stretches[0][1])
        #assert(len(pLDDT_pairs) == stretches[0][1])

        # create the ball tree to be used for queries
        coords_np = np.stack(arrays)
        sequence = "".join(seq_list)

        return (pLDDT_pairs, coords_np, sequence)

    # returns a set <pdb_fpath; return one model
    @staticmethod
    def AF_PDB_loader(pdb_fpath, dump=True):
        # chains = set(list_of_chains)

        if os.path.splitext(pdb_fpath)[1] == "":
            pdb_fpath = pdb_fpath + ".pdb"

        file_to_chains = dict()
        p=PDBParser()
        structure=p.get_structure(pdb_fpath, pdb_fpath)
        cs = {} # chain set

        # real size of the chain from sequences
        # https://biopython.org/docs/1.75/api/Bio.SeqIO.PdbIO.html
        # NB: parse() returns  a SetIO iterator
        # NB: record : Bio.SeqRecord.SeqRecord; record.seq : Bio.Seq.Seq
        num_aa_in_seq = dict()
        seq_of_chain = dict()
        for record in SeqIO.parse(pdb_fpath, "pdb-seqres"):
            #print("seq:", record.seq)
            chain_id = record.annotations["chain"]
            num_aa_in_seq[chain_id] = len(record.seq)
            seq_of_chain[chain_id] = record.seq

        # counting residues present in the chain
        # https://stackoverflow.com/questions/38027353/how-can-i-get-the-length-of-a-protein-chain-from-a-pdb-file-with-biopython
        model_index = -1
        ppb=PPBuilder()
        models = [model for model in structure]
        #assert(len(models)==1)
        return models[0]
